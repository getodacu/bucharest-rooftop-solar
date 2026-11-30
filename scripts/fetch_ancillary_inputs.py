"""Download or verify the pinned public GloBFP, canopy and terrain sources."""

import argparse
import csv
import hashlib
from pathlib import Path
import subprocess


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fetch(raw, downloads):
    with downloads.open(newline="") as stream:
        for source in csv.DictReader(stream):
            destination = raw / source["relative_path"]
            expected = source["sha256"]
            if destination.is_file():
                if checksum(destination) != expected:
                    raise ValueError(f"Cached input checksum mismatch: {destination}")
                print(f"Verified {destination}", flush=True)
                continue
            destination.parent.mkdir(parents=True, exist_ok=True)
            pending = destination.with_suffix(destination.suffix + ".part")
            if not (pending.is_file() and checksum(pending) == expected):
                subprocess.run([
                    "curl", "--fail", "--location", "--silent", "--show-error", "--retry", "3",
                    "--connect-timeout", "20", "--max-time", "450", "--continue-at", "-",
                    "--output", str(pending), source["url"],
                ], check=True)
            if checksum(pending) != expected:
                pending.unlink()
                raise ValueError(f"Downloaded checksum mismatch for {destination}")
            pending.replace(destination)
            print(f"Downloaded and verified {destination}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, default=Path("data/raw"))
    parser.add_argument("--catalog", type=Path, default=Path("config/ancillary-downloads.csv"))
    cli = parser.parse_args()
    fetch(cli.raw, cli.catalog)
