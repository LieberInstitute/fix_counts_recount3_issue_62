"""See 04_md5.sh. Usage: python3 04_md5.py <task> <tasks> <cores>"""
import hashlib
import os
import subprocess
import sys
import zlib
from multiprocessing import Pool
from pathlib import Path

main = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip())
files = main / "release/files"
out = main / "processed-data/release/04_md5"
MIB = 1024 * 1024


def one(path):
    md5, n, ok, gz = hashlib.md5(), 0, True, path.endswith(".gz")
    z = zlib.decompressobj(31)
    with open(files / path, "rb") as fh:
        first = fh.read(4)
        fh.seek(0)
        for chunk in iter(lambda: fh.read(4 * MIB), b""):
            md5.update(chunk)
            n += len(chunk)
            while gz and ok and chunk:
                try:
                    if z.eof:
                        z = zlib.decompressobj(31)
                    # In pieces, as some files have long runs of zeros
                    z.decompress(chunk, 32 * MIB)
                except zlib.error:
                    ok = False
                chunk = z.unused_data if z.eof else z.unconsumed_tail
    if gz:
        ok = ok and z.eof
    else:
        ok = first == bytes.fromhex("26fc8f88")
    return path, n, md5.hexdigest(), ok


if __name__ == "__main__":
    task, tasks, cores = map(int, sys.argv[1:])
    with open(main / "processed-data/release/03_build/files.tsv") as fh:
        paths = [x.split("\t")[0] for x in fh][1:]
    # The largest files first, each to the next task, back and forth
    with Pool(cores) as pool:
        size = pool.map(os.path.getsize, [files / x for x in paths], chunksize=200)
        order = [x for _, x in sorted(zip(size, paths), reverse=True)]
        mine = [x for i, x in enumerate(order) if (i % tasks if i // tasks % 2 == 0 else tasks - 1 - i % tasks) == task - 1]
        out.mkdir(parents=True, exist_ok=True)
        tmp = out / f"{task}.tmp"
        with open(tmp, "w") as fh:
            for x in pool.imap_unordered(one, mine):
                print(*x, sep="\t", file=fh)
        tmp.rename(out / f"{task}.tsv")
    print(len(mine), "files")
