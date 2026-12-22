"""Checks a file against its S3 ETag: s3_etag.py <file> <etag>.

The ETag is the md5 of the file, or, for files uploaded in parts, the md5 of
the md5s of the parts, followed by the number of parts. The recount3 files were
uploaded in parts of 8 MiB (the default of the AWS command line)."""
import hashlib
import sys

path, etag = sys.argv[1:3]
parts = etag.split("-")
size = 8 * 1024 * 1024
md5s, whole = [], hashlib.md5()
with open(path, "rb") as fh:
    for chunk in iter(lambda: fh.read(size), b""):
        md5s.append(hashlib.md5(chunk).digest())
        whole.update(chunk)
if len(parts) == 2:
    new = f"{hashlib.md5(b''.join(md5s)).hexdigest()}-{len(md5s)}"
else:
    new = whole.hexdigest()
if new != etag:
    print(f"{path}: ETag {etag}, found {new}", file=sys.stderr)
    sys.exit(1)
