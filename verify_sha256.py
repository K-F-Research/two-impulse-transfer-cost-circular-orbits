#!/usr/bin/env python3
# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
"""Check the SHA-256 of the files of this repository.

  python3 verify_sha256.py           check SHA256SUMS.txt and the certificates
  python3 verify_sha256.py --write   write SHA256SUMS.txt again (maintainers)

Part 1 compares every file with SHA256SUMS.txt (also readable by
`sha256sum -c SHA256SUMS.txt`). Part 2 checks, in each JSON certificate, the
hash recorded for each deposited file and the hash of the certificate itself.
Files are compared byte for byte: a copy in which an editor or git changed the
line endings (LF to CRLF) will not match.
"""
import hashlib
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
SUMS = 'SHA256SUMS.txt'
SKIP_DIRS = {'.git', '__pycache__', '.pytest_cache', '.ipynb_checkpoints'}


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def files():
    for folder, dirs, names in os.walk(ROOT):
        dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS and not d.endswith('.egg-info'))
        for name in sorted(names):
            if name != SUMS and not name.endswith('.pyc'):
                yield os.path.relpath(os.path.join(folder, name), ROOT).replace(os.sep, '/')


def check_sums():
    errors = 0
    listed = {}
    with open(os.path.join(ROOT, SUMS), encoding='utf-8') as fh:
        for line in fh:
            digest, name = line.rstrip('\n').split('  ', 1)
            listed[name] = digest
    for name, digest in listed.items():
        path = os.path.join(ROOT, *name.split('/'))
        if not os.path.exists(path):
            print('MISSING  ', name)
            errors += 1
        elif sha(path) != digest:
            print('DIFFERENT', name)
            errors += 1
    for name in sorted(set(files()) - set(listed)):
        print('not listed (ignored):', name)
    print(f'{SUMS}: {len(listed) - errors} of {len(listed)} files match')
    return errors


def recorded(node):
    """Yield (file name, hash) pairs recorded in a certificate."""
    if isinstance(node, dict):
        for key in ('file', 'script', 'path'):
            if isinstance(node.get(key), str) and isinstance(node.get('sha256'), str):
                yield node[key], node['sha256']
                break
        if 'certifying_script_sha256' in node:
            yield node['certifying_script'], node['certifying_script_sha256']
        for value in node.values():
            yield from recorded(value)
    elif isinstance(node, list):
        for value in node:
            yield from recorded(value)


def check_certificates():
    everything = list(files())
    errors = total = 0
    for name in everything:
        if not name.endswith('certificate.json'):
            continue
        folder = os.path.dirname(name)
        with open(os.path.join(ROOT, name), encoding='utf-8', newline='') as fh:
            text = fh.read()
        for target, digest in recorded(json.loads(text)):
            total += 1
            places = [f'{folder}/{target}', f'{os.path.dirname(folder)}/{target}', target]
            places += [f for f in everything if os.path.basename(f) == os.path.basename(target)
                       and os.path.basename(target) != 'README.md']
            path = next((f for f in places if f in everything), None)
            if name.endswith('hohmann_endpoint_certificate.json') and target == 'README.md':
                path = f'{os.path.dirname(folder)}/README.md'
            if path is None or sha(os.path.join(ROOT, path)) != digest:
                print('DIFFERENT', target, 'recorded in', name)
                errors += 1
        match = re.search(r'"certificate_sha256": "([0-9a-f]{64})"', text)
        if match:
            total += 1
            blank = text[:match.start(1)] + text[match.end(1):]
            if hashlib.sha256(blank.encode('utf-8')).hexdigest() != match.group(1):
                print('DIFFERENT own hash of', name)
                errors += 1
    print(f'certificates: {total - errors} of {total} recorded hashes match')
    return errors


if __name__ == '__main__':
    if '--write' in sys.argv[1:]:
        with open(os.path.join(ROOT, SUMS), 'w', encoding='utf-8', newline='\n') as fh:
            for name in files():
                fh.write(f'{sha(os.path.join(ROOT, *name.split("/")))}  {name}\n')
        print('written:', SUMS)
    bad = check_sums() + check_certificates()
    print('ALL HASHES MATCH' if bad == 0 else f'{bad} PROBLEM(S)')
    sys.exit(1 if bad else 0)
