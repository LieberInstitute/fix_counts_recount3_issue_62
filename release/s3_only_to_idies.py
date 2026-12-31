"""Copies to the IDIES copy of recount3 the files that are only on S3.

These are the projects added to recount3 after its original release: LIBD, ANSWER_ALS,
TARGET_ALS, ega and more SRA projects of human and mouse, and all the rat, pig and rabbit
data. On 2026-12-31 there were 20,451 files, 1.9 TB.

Run it on a computer that can write to the IDIES folder. S3 is public, so it needs no AWS
credentials: only python3 (3.6 or newer, without other packages) and curl. <DEST> is the
folder with human/ and mouse/, which is https://data.idies.jhu.edu/recount3/data on the web.

    python3 s3_only_to_idies.py list <DEST>
        Lists all the files of recount3 on S3 (about 1.2 million), and looks for them in
        DEST. Changes nothing in DEST. Writes, next to this script:
        * s3_only.files.tsv: the files to copy
        * s3_only.lists.tsv: the lists of projects to add or replace at the end
        * s3_only.different.tsv: other files that have another size at IDIES. They are only
          reported: this script does not change them.
    python3 s3_only_to_idies.py copy <DEST> [jobs]
        Copies the files of s3_only.files.tsv, 8 at the same time by default. It only adds
        files. The new projects are not visible in recount3 yet.
    python3 s3_only_to_idies.py lists <DEST>
        Looks again for all the files and, only if none is missing, adds or replaces the
        lists of projects (homes_index and *.recount_project.MD.gz). recount3 then finds the
        new projects at IDIES. The old lists are saved in s3_only.old_lists/.

To try it first with a small part, use ONLY with the start of the paths in the 3 steps:

    ONLY=rat/ python3 s3_only_to_idies.py list <DEST>

Each file is downloaded to <file>.part, compared with the size and the checksum (ETag) of S3,
and only then gets its name. If it stops, run the same step again: the files that are already
there are not downloaded again. It never deletes other files."""
import hashlib
import html
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.parse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
BUCKET = "https://recount-opendata.s3.amazonaws.com/"
ROOT = "recount3/release/"
ONLY = os.environ.get("ONLY", "")
MIB = 1024 * 1024
KEY = re.compile("<Key>(.*?)</Key>.*?<ETag>(.*?)</ETag>.*?<Size>(\\d+)</Size>", re.S)
## The files that tell recount3 which projects there are. Those of each project have its name:
## sra.recount_project.SRP009615.MD.gz
LISTS = re.compile("^[^/]+/(homes_index|data_sources/[^/]+/metadata/[^/.]+\\.recount_project\\.MD\\.gz)$")


def curl(*args):
    p = subprocess.run(["curl", "-sS", "--connect-timeout", "30"] + list(args), stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return p.returncode, p.stdout.decode(), p.stderr.decode().strip()


## Files on S3 -----------------------------------------------------------------


def ls(prefix, by_folder=False):
    """Files of S3 with a prefix, as (path, bytes, etag). With by_folder, only the files of
    that folder, and its folders"""
    files, folders, token = [], [], None
    while True:
        q = {"list-type": "2", "prefix": ROOT + prefix}
        if by_folder:
            q["delimiter"] = "/"
        if token:
            q["continuation-token"] = token
        for i in range(6):
            code, x, err = curl("--max-time", "120", BUCKET + "?" + urllib.parse.urlencode(q))
            if code == 0 and "</ListBucketResult>" in x:
                break
            time.sleep(2 ** i)
        else:
            sys.exit("Could not list {}: {} {}".format(prefix, err, x[:300]))
        y = [(html.unescape(k)[len(ROOT):], int(s), html.unescape(e).strip('"')) for k, e, s in KEY.findall(x)]
        z = [html.unescape(k)[len(ROOT):] for k in re.findall("<CommonPrefixes><Prefix>(.*?)<", x)]
        ## Every file and folder of the answer was read
        assert int(re.search("<KeyCount>(\\d+)<", x).group(1)) == len(y) + len(z), prefix
        files += y
        folders += z
        token = re.search("<NextContinuationToken>(.*?)<", x)
        if not token:
            return files, folders
        token = html.unescape(token.group(1))


def ls_all():
    """All the files, looking at many folders at the same time"""
    files, level = [], [""]
    with ThreadPoolExecutor(24) as ex:
        ## human/data_sources/sra/gene_sums/15/
        for _ in range(5):
            res = list(ex.map(lambda p: ls(p, True), level))
            files += [f for x, _ in res for f in x]
            level = [p for _, y in res for p in y if p.startswith(ONLY) or ONLY.startswith(p)]
        for x, _ in ex.map(ls, level):
            files += x
    ## Names that end in / are empty objects for the folders
    return sorted(f for f in files if f[0] and not f[0].endswith("/") and f[0].startswith(ONLY))


## Checks ----------------------------------------------------------------------


def md5_parts(file, size=None):
    """md5 sum of a file, or the list of those of its parts"""
    res = []
    with open(file, "rb") as fh:
        while True:
            h, left = hashlib.md5(), size
            while left is None or left > 0:
                x = fh.read(MIB if left is None else min(MIB, left))
                if not x:
                    break
                h.update(x)
                if left is not None:
                    left -= len(x)
            else:
                res.append(h)
                continue
            if size is None or left < size:
                res.append(h)
            return res


def right(file, path, size, etag):
    """Has a file the size and the checksum of S3? The ETag is the md5 sum, or for a file
    uploaded in parts, the md5 sum of the md5 sums of its parts and the number of parts"""
    if not os.path.exists(file) or os.path.getsize(file) != size:
        return False
    if "-" not in etag:
        return md5_parts(file)[0].hexdigest() == etag
    ## S3 tells the size of the first part
    for i in range(5):
        _, x, _ = curl("-I", "--max-time", "120", url(path) + "?partNumber=1")
        part = re.search("content-length: *(\\d+)", x, re.I)
        if part and re.search("^HTTP/[0-9.]+ 206", x, re.M):
            break
        time.sleep(2 ** i)
    else:
        return False
    y = md5_parts(file, int(part.group(1)))
    return "{}-{}".format(hashlib.md5(b"".join(h.digest() for h in y)).hexdigest(), len(y)) == etag


## Copy ------------------------------------------------------------------------


def url(path):
    return BUCKET + urllib.parse.quote(ROOT + path)


def copy(f):
    """Downloads a file, checks it, and gives it its name"""
    path, size, etag = f
    to = os.path.join(DEST, path)
    part, err = to + ".part", ""
    os.makedirs(os.path.dirname(to), exist_ok=True)
    for i in range(5):
        ## Some versions of curl end without an error after a 404 with --retry, so the
        ## file is always compared with S3
        _, code, err = curl("-f", "--speed-limit", "1000", "--speed-time", "120", "-w", "%{http_code}", "-o", part, url(path))
        if code == "200":
            ## curl does not write empty files
            if size == 0:
                open(part, "w").close()
            if right(part, path, size, etag):
                os.replace(part, to)
                return "copied"
            err = "not the size or checksum of S3"
        time.sleep(2 ** i)
    if os.path.exists(part):
        os.remove(part)
    return "FAILED ({})".format(err)


def copy_all(files, jobs):
    """Copies files, writes the log, and returns how many failed"""
    failed, done, total, start, last = 0, 0, sum(f[1] for f in files), time.time(), time.time()
    with open(os.path.join(HERE, "s3_only.log.txt"), "a") as log, ThreadPoolExecutor(jobs) as ex:
        for n, (f, res) in enumerate(zip(files, ex.map(copy, files)), 1):
            print(res, f[0], sep="\t", file=log, flush=True)
            failed += res != "copied"
            done += f[1]
            if time.time() - last > 60 or n == len(files):
                last = time.time()
                print("{:,} of {:,} files, {:.1f} of {:.1f} GB, {:.0f} minutes, {} failed".format(
                    n, len(files), done / 1e9, total / 1e9, (last - start) / 60, failed), flush=True)
    return failed


## Steps -----------------------------------------------------------------------


def compare():
    """Files of S3 that are missing or different in DEST"""
    print("Listing the files on S3", flush=True)
    s3 = ls_all()
    print("{:,} files on S3, {:.2f} TB. Looking for them in {}".format(len(s3), sum(f[1] for f in s3) / 1e12, DEST), flush=True)

    def size(f):
        try:
            return os.stat(os.path.join(DEST, f[0])).st_size
        except FileNotFoundError:
            return None

    with ThreadPoolExecutor(16) as ex:
        here = list(ex.map(size, s3, chunksize=1000))
    missing, lists, different = [], [], []
    for f, n in zip(s3, here):
        if LISTS.match(f[0]):
            if n is None or not right(os.path.join(DEST, f[0]), *f):
                lists.append(f)
        elif n is None:
            missing.append(f)
        elif n != f[1]:
            different.append(f)
    for name, x in (("files", missing), ("lists", lists), ("different", different)):
        with open(os.path.join(HERE, "s3_only.{}.tsv".format(name)), "w") as fh:
            print("path", "bytes", "etag", sep="\t", file=fh)
            for f in x:
                print(*f, sep="\t", file=fh)
    print("{:,} files to copy, {:.1f} GB: s3_only.files.tsv".format(len(missing), sum(f[1] for f in missing) / 1e9))
    n = defaultdict(lambda: [0, 0])
    for f in missing:
        k = "/".join(f[0].split("/")[:3])
        n[k][0] += 1
        n[k][1] += f[1]
    for k in sorted(n):
        print("    {:32} {:>7,} files {:>8.1f} GB".format(k, n[k][0], n[k][1] / 1e9))
    print("{} lists of projects to add or replace at the end: s3_only.lists.tsv".format(len(lists)))
    print("{:,} other files with another size at IDIES, not changed: s3_only.different.tsv".format(len(different)))
    return missing, lists


def check_space(files):
    need, free = sum(f[1] for f in files), shutil.disk_usage(DEST).free
    print("{:.2f} TB to copy, {:.2f} TB free".format(need / 1e12, free / 1e12))
    if need * 1.05 > free:
        sys.exit("There is not enough space")


def step_copy(jobs):
    file = os.path.join(HERE, "s3_only.files.tsv")
    if not os.path.exists(file):
        sys.exit("Run the step list first")
    with open(file) as fh:
        files = [x.rstrip("\n").split("\t") for x in fh][1:]
    files = [(p, int(s), e) for p, s, e in files if p.startswith(ONLY)]
    ## A file only gets its name after checking it, so its size is enough here
    todo = [f for f in files if not (os.path.exists(os.path.join(DEST, f[0])) and os.path.getsize(os.path.join(DEST, f[0])) == f[1])]
    print("{:,} files, {:,} of them already there".format(len(files), len(files) - len(todo)))
    if todo:
        check_space(todo)
        failed = copy_all(todo, jobs)
        if failed:
            sys.exit("{} files FAILED: see s3_only.log.txt, and run this step again".format(failed))
    print("All the files are there. The last step is lists")


def step_lists():
    missing, lists = compare()
    if missing:
        sys.exit("{:,} files are missing: run the step copy first. The lists did not change".format(len(missing)))
    for f in lists:
        old = os.path.join(DEST, f[0])
        save = os.path.join(HERE, "s3_only.old_lists", f[0])
        ## Keeps the first copy if this step runs again
        if os.path.exists(old) and not os.path.exists(save):
            os.makedirs(os.path.dirname(save), exist_ok=True)
            shutil.copy2(old, save)
    ## homes_index goes last, because it makes the lists of the new sources visible
    failed = copy_all([f for f in lists if not f[0].endswith("/homes_index")], 1) if lists else 0
    if not failed:
        homes = [f for f in lists if f[0].endswith("/homes_index")]
        failed = copy_all(homes, 1) if homes else 0
    if failed:
        sys.exit("{} lists FAILED: see s3_only.log.txt, and run this step again".format(failed))
    print("Done: IDIES has all the files and lists of S3" + (" that start with " + ONLY if ONLY else ""))


if __name__ == "__main__":
    if len(sys.argv) < 3 or sys.argv[1] not in ("list", "copy", "lists"):
        sys.exit(__doc__)
    DEST = sys.argv[2]
    if not all(os.path.isdir(os.path.join(DEST, x)) for x in ("human", "mouse")):
        sys.exit("{} has to have the folders human and mouse".format(DEST))
    if sys.argv[1] == "list":
        compare()
    elif sys.argv[1] == "copy":
        step_copy(int(sys.argv[3]) if len(sys.argv) > 3 else 8)
    else:
        step_lists()
