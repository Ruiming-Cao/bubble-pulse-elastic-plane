"""Verify the unpacked release or its eleven regenerated proof files."""
from pathlib import Path
from hashlib import sha256
import argparse

ROOT = Path(__file__).resolve().parent
PROOFS = {
    'data/certificate.txt', 'data/certificates.json', 'data/stationary.txt',
    'data/harmonic.txt', 'data/single_coincidence.txt', 'data/terminal_peak.txt',
    'data/halfspace.txt', 'data/limit_proof.txt', 'data/return_proof.txt',
    'data/endpoint_count.txt', 'data/gap_proof.txt'
}


def verify(proofs_only=False):
    manifest = (ROOT / 'SHA256SUMS.txt').read_bytes()
    if b'\r' in manifest:
        raise SystemExit('The release manifest must use LF line endings.')
    checked = set()
    failures = []
    for line in manifest.decode('utf-8').splitlines():
        expected, name = line.split('  ', 1)
        if proofs_only and name not in PROOFS:
            continue
        path = (ROOT / name).resolve()
        if ROOT not in path.parents or name in checked:
            raise SystemExit('Unexpected entry in manifest: ' + name)
        checked.add(name)
        if not path.is_file():
            failures.append(name + ' (missing)')
            continue
        data = path.read_bytes()
        if sha256(data).hexdigest() != expected:
            failures.append(name + ' (checksum differs)')
        if name in PROOFS and b'\r' in data:
            failures.append(name + ' (unexpected CR)')
    if not PROOFS.issubset(checked):
        raise SystemExit('Missing proof file in manifest.')
    if failures:
        raise SystemExit('\n'.join(failures))
    print('Verified %d files. All eleven proof outputs match the release.' % len(checked))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--proofs', action='store_true', help='check only the ten logs and JSON certificate')
    verify(parser.parse_args().proofs)
