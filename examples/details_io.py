"""Per-fit side files: one JSON record per fit, appended as its own gzip member.

Each append opens the file, writes one gzip member holding one JSON line, closes it and
fsyncs, so a crash can damage at most the last member. `load_details` reads every complete
record, stops at a damaged tail, and reports whether the file was clean; `repair_details`
rewrites a damaged file from its complete records. Records are keyed like the CSV rows; if a
key appears twice (a crash between the side file and the CSV, then a resume), the last
record wins.
"""
import gzip
import json
import os
import zlib


def append_record(path, record):
    with open(path, "ab") as raw:
        with gzip.GzipFile(fileobj=raw, mode="ab") as gz:
            gz.write((json.dumps(record, separators=(",", ":")) + "\n").encode("utf-8"))
        raw.flush()
        os.fsync(raw.fileno())


def load_details(path):
    """(records, clean): every complete record in file order; clean=False if the tail was damaged.

    Members are decoded one by one, and a member counts only if it ends with a verified
    gzip trailer (CRC-32 and length): a record whose member was cut off is dropped even if
    its JSON line happens to be complete.
    """
    records = []
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return records, True
    with open(path, "rb") as fh:
        data = fh.read()
    while data:
        d = zlib.decompressobj(wbits=31)  # gzip framing; eof only after a valid trailer
        try:
            out = d.decompress(data)
        except zlib.error:
            return records, False
        if not d.eof:
            return records, False
        try:
            records += [json.loads(line) for line in out.decode("utf-8").splitlines() if line.strip()]
        except (json.JSONDecodeError, UnicodeDecodeError):
            return records, False
        data = d.unused_data
    return records, True


def latest_by_key(records, keys):
    """{key tuple (as strings): last record with that key}."""
    out = {}
    for r in records:
        out[tuple(str(r[k]) for k in keys)] = r
    return out


def repair_details(path):
    """Rewrite a damaged side file from its complete records; returns the number kept."""
    records, clean = load_details(path)
    if clean:
        return len(records)
    tmp = path + ".tmp"
    if os.path.exists(tmp):
        os.remove(tmp)
    for r in records:
        append_record(tmp, r)
    os.replace(tmp, path)
    return len(records)
