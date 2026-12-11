#!/usr/bin/env python3
"""Verify public payload integrity and exact certificate compatibility.

The default mode checks every distributed payload against its sealed manifest.
The --working-copy mode permits regenerated receipt bytes while checking all
unchanged sources, analytic text, data and current certificate compatibility.
Neither mode replays the numerical producers or proves an analytic lemma.
"""
from pathlib import Path, PurePosixPath
import argparse
import hashlib
import json
import re
import sys

sys.dont_write_bytecode = True
from check_public_certificates import verify_certificates

ROOT = Path(__file__).resolve().parent
HASH = re.compile(r'^[0-9a-f]{64}$')


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def safe_path(name):
    relative = PurePosixPath(name)
    if not name or relative.is_absolute() or '..' in relative.parts or '\\' in name:
        raise ValueError('Invalid manifest path: ' + repr(name))
    return ROOT.joinpath(*relative.parts)


def parse_checksums(path):
    records = {}
    for line in path.read_text().splitlines():
        if not line:
            continue
        checksum, name = line.split('  ', 1)
        if not HASH.fullmatch(checksum) or name in records:
            raise ValueError('Invalid or duplicate checksum record: ' + name)
        safe_path(name)
        records[name] = checksum
    return records


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--working-copy', action='store_true',
                        help='Allow regenerated receipt bytes; retain all source/data/proof pins.')
    args = parser.parse_args()
    manifest = json.loads((ROOT / 'PUBLICATION_MANIFEST.json').read_text())
    require(manifest['schema_version'] == 1, 'Unsupported manifest schema')
    payloads = manifest['public_files']
    public_by_name = {}
    regenerated = []
    checked = 0
    for row in payloads:
        name = row['path']
        require(name not in public_by_name, 'Duplicate public payload: ' + name)
        require(HASH.fullmatch(row['sha256']) is not None, 'Invalid public hash: ' + name)
        path = safe_path(name)
        require(path.is_file(), 'Missing public payload: ' + name)
        public_by_name[name] = row
        identical = path.stat().st_size == row['bytes'] and digest(path) == row['sha256']
        if args.working_copy and row['role'] == 'generated_certificate_receipt':
            if not identical:
                regenerated.append(name)
        else:
            require(identical, 'Public payload differs from sealed bytes: ' + name)
            checked += 1

    checksums = parse_checksums(ROOT / 'SHA256SUMS.txt')
    expected_names = set(public_by_name) | {'PUBLICATION_MANIFEST.json'}
    require(set(checksums) == expected_names, 'Present-file manifest coverage differs')
    require(checksums['PUBLICATION_MANIFEST.json'] == digest(ROOT / 'PUBLICATION_MANIFEST.json'),
            'Provenance manifest hash differs')
    for name, row in public_by_name.items():
        require(checksums[name] == row['sha256'], 'Manifest disagreement: ' + name)

    baseline = manifest['baseline_files']
    baseline_names = set()
    withheld = {}
    for row in baseline:
        name = row['original_path']
        require(name not in baseline_names, 'Duplicate historical path: ' + name)
        baseline_names.add(name)
        require(HASH.fullmatch(row['original_sha256']) is not None, 'Invalid historical hash: ' + name)
        safe_path(name)
        if row['disposition'] == 'included_unchanged':
            current = public_by_name[row['public_path']]
            require(current['sha256'] == row['original_sha256'], 'Invalid unchanged identity: ' + name)
            require(current['bytes'] == row['original_bytes'], 'Invalid unchanged size: ' + name)
        elif row['disposition'] in ('adapted_for_publication', 'superseded_by_publication'):
            require(row['public_path'] in public_by_name, 'Missing replacement: ' + name)
            withheld[name] = row['original_sha256']
        elif row['disposition'] == 'withheld':
            previous = safe_path(name)
            require(not previous.is_file() or digest(previous) != row['original_sha256'],
                    'Withheld historical contents are present: ' + name)
            withheld[name] = row['original_sha256']
        else:
            raise AssertionError('Unrecognised historical disposition: ' + name)
    require(len(baseline) == manifest['baseline_archive']['members'], 'Historical catalogue coverage differs')
    require(parse_checksums(ROOT / 'WITHHELD_SHA256SUMS.txt') == withheld,
            'Withheld-content checksum catalogue differs')

    index = json.loads((ROOT / 'CERTIFICATE_INDEX.json').read_text())
    for row in index['analytic_manuscript_sources']:
        require(digest(safe_path(row['path'])) == row['sha256'], 'Analytic source identity differs: ' + row['path'])
    for certificate in index['certificates']:
        for row in certificate['files']:
            require(row['path'] in public_by_name, 'Certificate refers outside public supplement: ' + row['path'])
            if not (args.working_copy and row['role'] == 'generated_certificate_receipt'):
                require(digest(safe_path(row['path'])) == row['sha256'], 'Certificate dependency differs: ' + row['path'])
    compatibility = verify_certificates(ROOT)
    report = {
        'status': ('PASS_PUBLICATION_WORKING_COPY_COMPATIBILITY' if args.working_copy
                   else 'PASS_PUBLICATION_RELEASE_INTEGRITY_AND_COMPATIBILITY'),
        'public_payloads': len(payloads),
        'present_file_checksum_entries': len(checksums),
        'unchanged_public_payload_hashes_checked': checked,
        'historical_files_catalogued': len(baseline),
        'withheld_historical_contents_catalogued': len(withheld),
        'withheld_contents_read_or_required': False,
        'regenerated_receipts': regenerated,
        'certificate_compatibility': compatibility,
        'scope': 'Integrity and exact compatibility, not a replay of all producers or an analytic proof.'
    }
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
