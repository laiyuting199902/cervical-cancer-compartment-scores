#!/usr/bin/env python3
"""Restore only the two reference graphics from the companion code archive."""
import argparse
import hashlib
from pathlib import Path
import zipfile

ASSETS = {
    "Fig4.pdf": "6e0291cb5074163245375d6e2ba795bdc16bf47aab55e794e733b3dcbeb627f8",
    "Graphical_Abstract.svg": "820b24f8de2f236200ed4ac8be96069fe4dd381dc93ffe48fed22829dee5a2c2",
}
PREFIX = "ref_data/frozen_p2_assets/"
ROOT = Path(__file__).resolve().parents[1]


def load_assets(archive):
    assets = {}
    with zipfile.ZipFile(archive) as z:
        for name, expected in ASSETS.items():
            path = PREFIX + name
            if z.namelist().count(path) != 1 or z.getinfo(path).file_size > 1_000_000:
                raise ValueError(f"Missing or ambiguous reference asset: {path}")
            content = z.read(path)
            if hashlib.sha256(content).hexdigest() != expected:
                raise ValueError(f"Reference asset does not match the study version: {name}")
            assets[name] = content
    return assets


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Additional file 7 (.zip)")
    assets = load_assets(parser.parse_args().archive)
    target = ROOT / PREFIX
    target.mkdir(parents=True, exist_ok=True)
    for name, content in assets.items():
        file = target / name
        if file.exists() and file.read_bytes() != content:
            raise FileExistsError(f"Refusing to replace a different local file: {file}")
    for name, content in assets.items():
        file = target / name
        if not file.exists():
            with file.open("xb") as out:
                out.write(content)
        print(f"Verified {PREFIX}{name}")


if __name__ == "__main__":
    main()
