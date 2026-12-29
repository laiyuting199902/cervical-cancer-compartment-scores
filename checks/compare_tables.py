#!/usr/bin/env python3
"""Compare locally generated outputs with checksums from the reference run."""
import argparse
import hashlib
from pathlib import Path


def digest(path):
    value = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            value.update(chunk)
    return value.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--analysis-only', action='store_true', help='Exclude figure provenance and all figures.')
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    expected = (root / 'checks' / 'reference_outputs.sha256').read_text().splitlines()
    count = 0
    failures = 0
    for record in expected:
        sha, name = record.split('  ', 1)
        if args.analysis_only and not name.startswith(('results/00_', 'results/01_', 'results/02_', 'results/03_', 'results/04_')):
            continue
        count += 1
        file = root / name
        if not file.is_file() or digest(file) != sha:
            print('Missing or different:', name)
            failures += 1
    print(f'{count - failures}/{count} files match the reference run.')
    if not count or failures:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
