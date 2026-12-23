"""Checks a file against its S3 ETag: s3_etag.py <file> <etag>.

The ETag is the md5 of the file, or, for files uploaded in parts, the md5 of
the md5s of the parts, followed by the number of parts. Most recount3 files were
uploaded in parts of 8 MiB (the default of the AWS command line), and some in
parts of 16 MiB. Tries the part sizes that give the number of parts of the
ETag."""
import hashlib
import os
import sys

MIB = 1024 * 1024


def multipart_etag(path, size):
    md5s = []
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(size), b""):
            md5s.append(hashlib.md5(chunk).digest())
    return f"{hashlib.md5(b''.join(md5s)).hexdigest()}-{len(md5s)}"


def md5(path):
    whole = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(MIB), b""):
            whole.update(chunk)
    return whole.hexdigest()


path, etag = sys.argv[1:3]
if "-" in etag:
    n = int(etag.split("-")[1])
    total = os.path.getsize(path)
    sizes = [s * MIB for s in (8, 16, 5, 10, 15, 32, 50, 64, 100, 128, 256, 512)]
    found = [multipart_etag(path, s) for s in sizes if -(-total // s) == n]
else:
    found = [md5(path)]
if etag not in found:
    print(f"{path}: ETag {etag}, found {found}", file=sys.stderr)
    sys.exit(1)
