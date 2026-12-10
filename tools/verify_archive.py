"""Verify archive checksums and provenance; no scientific analyses are run."""
import hashlib
import json
from pathlib import Path


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def main():
    root = Path(__file__).resolve().parents[1]
    manifest = root / 'metadata' / 'SHA256SUMS.txt'
    failures = []
    checked = 0
    for line in manifest.read_text(encoding='utf-8').splitlines():
        expected, relative = line.split('  ', 1)
        path = (root / relative).resolve()
        if not path.is_relative_to(root):
            failures.append(relative + ': unsafe path')
        elif not path.is_file() or sha256(path) != expected:
            failures.append(relative + ': missing or changed')
        checked += 1
    print(json.dumps({'checked': checked, 'failures': failures,
                      'scope': 'file integrity only'}, ensure_ascii=False, indent=2))
    raise SystemExit(1 if failures else 0)


if __name__ == '__main__':
    main()
