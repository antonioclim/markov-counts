"""Check the distribution and optionally reproduce every retained output file."""
import argparse
import hashlib
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
MANIFEST = 'SHA256SUMS.txt'


def fingerprint(folder, checkout=False):
    found, names = {}, set()
    for path in folder.iterdir():
        if checkout and path.name == '.git' and (path.is_dir() or path.is_file()) and not path.is_symlink():
            continue
        if path.is_symlink() or getattr(path, 'is_junction', lambda: False)():
            raise ValueError(f'linked entry {path.name}')
        if path.is_dir():
            group = fingerprint(path)
            if not group:
                raise ValueError(f'empty directory {path.name}')
            found.update({f'{path.name}/{n}': h for n,h in group.items()})
        elif path.is_file():
            found[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        else:
            raise ValueError(f'unsupported entry {path.name}')
        if path.name.casefold() in names:
            raise ValueError('case collision')
        names.add(path.name.casefold())
    return found


def verify():
    actual = fingerprint(ROOT, True)
    manifest = actual.pop(MANIFEST, None)
    if not manifest:
        raise ValueError('missing manifest')
    expected = {}
    for row in (ROOT / MANIFEST).read_text('utf-8').splitlines():
        digest, sep, name = row.partition('  ')
        if not (sep and name and re.fullmatch('[a-f0-9]{64}', digest)) or name in expected:
            raise ValueError('invalid manifest')
        expected[name] = digest
    if not expected or actual != expected:
        raise ValueError('file set or contents differ from the manifest')
    return manifest, actual


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('--replay', action='store_true', help='reproduce and compare all nine outputs')
    args = parser.parse_args()
    before = verify()
    print('PASS distribution including manifest:', len(before[1]) + 1, 'files', flush=True)
    if args.replay:
        with tempfile.TemporaryDirectory() as work:
            output = Path(work) / 'results'
            flags = ['-IBS'] + (['-O'] if sys.flags.optimize else [])
            subprocess.run([sys.executable, *flags, str(ROOT / 'software' / 'verify.py'),
                            '--certificates', '--output', str(output)], cwd=work, check=True)
            generated = fingerprint(output)
            if len(generated) != 9 or generated != fingerprint(ROOT / 'results'):
                raise ValueError('reproduction mismatch')
        if verify() != before:
            raise ValueError('the distribution changed during verification')
        print('PASS all nine output files match byte for byte')


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        raise SystemExit(f'FAIL {error}')
