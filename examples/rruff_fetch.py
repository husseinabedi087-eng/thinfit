"""Fetch single members of the RRUFF bulk zip archives with HTTP range requests.

The RRUFF site (rruff.net) serves powder XRD data only as bulk archives (XY_RAW.zip,
88 MB). This script reads the archive's central directory and the requested members
with HTTP Range requests, so only those files are downloaded, not the whole archive.

Usage:
  python examples/rruff_fetch.py list  <archive> <pattern> [<pattern> ...]
  python examples/rruff_fetch.py fetch <archive> <out_dir> <member> [<member> ...]
  python examples/rruff_fetch.py study8 [<out_dir>]
<archive> is e.g. XY_RAW or XY_Processed.

`study8` downloads the four files used by Study 8 (zincite R050419, galena R070325: raw
profiles from XY_RAW.zip, metadata from DIF.zip) into data/rruff/ (default) and checks each
against data/rruff/SHA256SUMS. The RRUFF files are not redistributed with this repository.
"""
import hashlib
import io
import os
import sys
import urllib.request
import zipfile

BASE = "https://www.rruff.net/zipped_data_files/powder/"


class HttpRangeFile(io.RawIOBase):
    """Read-only, seekable file object over HTTP Range requests (enough for zipfile)."""

    def __init__(self, url):
        self.url, self.pos, self.bytes_fetched = url, 0, 0
        req = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(req, timeout=60) as r:
            self.size = int(r.headers["Content-Length"])

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = {0: offset, 1: self.pos + offset, 2: self.size + offset}[whence]
        return self.pos

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        if n == 0 or self.pos >= self.size:
            return b""
        end = min(self.pos + n, self.size) - 1
        req = urllib.request.Request(self.url, headers={"Range": f"bytes={self.pos}-{end}"})
        with urllib.request.urlopen(req, timeout=120) as r:
            data = r.read()
        self.pos += len(data)
        self.bytes_fetched += len(data)
        return data

    def readinto(self, b):
        data = self.read(len(b))
        b[:len(data)] = data
        return len(data)


def open_archive(name):
    f = HttpRangeFile(BASE + name + ".zip")
    return f, zipfile.ZipFile(f)


HERE = os.path.dirname(os.path.abspath(__file__))
RRUFF_DIR = os.path.join(os.path.dirname(HERE), "data", "rruff")


def fetch_study8(out):
    """Fetch the Study 8 members by file name and verify them against SHA256SUMS."""
    want = {}
    with open(os.path.join(RRUFF_DIR, "SHA256SUMS"), encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                digest, name = line.split(None, 1)
                want[name.strip()] = digest
    os.makedirs(out, exist_ok=True)
    bad = 0
    for archive in ("XY_RAW", "DIF"):
        f, z = open_archive(archive)
        for info in z.infolist():
            name = os.path.basename(info.filename)
            if name in want:
                data = z.read(info)  # CRC-checked by zipfile
                ok = hashlib.sha256(data).hexdigest() == want[name]
                bad += not ok
                with open(os.path.join(out, name), "wb") as fh:
                    fh.write(data)
                print(f"{'OK ' if ok else 'BAD'} {name} ({len(data)} bytes)")
                want[name] = None
    missing = [n for n, d in want.items() if d is not None]
    for n in missing:
        print(f"MISSING {n}")
    if bad or missing:
        sys.exit("RRUFF files differ from the ones used in the paper (see data/rruff/README.md)")
    print("all four files match the checksums")


def main():
    if sys.argv[1] == "study8":
        fetch_study8(sys.argv[2] if len(sys.argv) > 2 else RRUFF_DIR)
        return
    cmd, archive = sys.argv[1], sys.argv[2]
    f, z = open_archive(archive)
    if cmd == "list":
        pats = [p.lower() for p in sys.argv[3:]]
        for i in z.infolist():
            if any(p in i.filename.lower() for p in pats):
                print(f"{i.file_size:>9}  {i.date_time}  {i.filename}")
        print(f"(archive {f.size} bytes, {len(z.infolist())} members; fetched {f.bytes_fetched} bytes)")
    elif cmd == "fetch":
        out = sys.argv[3]
        os.makedirs(out, exist_ok=True)
        for member in sys.argv[4:]:
            data = z.read(member)  # CRC-checked by zipfile
            path = os.path.join(out, os.path.basename(member))
            with open(path, "wb") as fh:
                fh.write(data)
            print(f"wrote {path} ({len(data)} bytes)")
        print(f"(fetched {f.bytes_fetched} of {f.size} archive bytes)")


if __name__ == "__main__":
    main()
