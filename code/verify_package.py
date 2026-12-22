#!/usr/bin/env python3
"""Check the repository against the file sizes and SHA-256 hashes in MANIFEST_SHA256.csv."""

import argparse
import csv
import hashlib
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# Skip local environments and generated results before walking the tree.
EXCLUDED = {
    ".git",
    ".venv",
    "__pycache__",
    ".pytest_cache",
    ".ruff_cache",
    "reproduced_output",
    "redrawn_figures",
}
MANIFEST = "MANIFEST_SHA256.csv"


def files():
    """Yield source and reference files in a stable order, independent of platform."""
    paths = []
    for directory, folders, names in os.walk(ROOT):
        folders[:] = [d for d in folders if d not in EXCLUDED]
        for name in names:
            path = Path(directory) / name
            if path == ROOT / MANIFEST or path.suffix in {".pyc", ".pyo"}:
                continue
            paths.append((path, path.relative_to(ROOT).as_posix()))
    yield from sorted(paths, key=lambda item: item[1])


def matches(data, row):
    """Check both the length and the digest of one file."""
    return (
        len(data) == int(row["size_bytes"]) and hashlib.sha256(data).hexdigest() == row["sha256"]
    )


def main():
    """Report missing, modified and unexpected files. Only --write replaces the manifest."""
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--write", action="store_true", help="Rebuild the manifest for a new release"
    )
    mode.add_argument(
        "--git-eol",
        action="store_true",
        help="Also check text files after reversing Git's LF to CRLF conversion",
    )
    args = parser.parse_args()
    manifest = ROOT / MANIFEST
    if args.write:
        with manifest.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["relative_path", "size_bytes", "sha256"])
            for path, rel in files():
                data = path.read_bytes()
                writer.writerow([rel, len(data), hashlib.sha256(data).hexdigest()])
        print(f"Wrote {manifest}")
        return

    if not manifest.is_file():
        raise SystemExit(f"Missing {MANIFEST}")
    with manifest.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise SystemExit("The manifest is empty.")
    actual = {rel: p for p, rel in files()}
    failures = []
    converted = 0
    for row in rows:
        rel = row["relative_path"]
        path = actual.pop(rel, None)
        if path is None:
            failures.append(f"{rel} missing or duplicated in manifest")
            continue
        data = path.read_bytes()
        if matches(data, row):
            continue
        if args.git_eol and b"\0" not in data and matches(data.replace(b"\r\n", b"\n"), row):
            converted += 1
        else:
            failures.append(f"{rel} checksum or size mismatch")
    failures.extend(f"{rel} unlisted" for rel in sorted(actual))
    if failures:
        raise SystemExit("\n".join(failures))
    if converted:
        print(f"Matched {converted} text files after reversing Git line-ending conversion.")
    print(f"Integrity check passed for {len(rows)} files")


if __name__ == "__main__":
    main()
