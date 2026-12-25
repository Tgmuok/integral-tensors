#!/usr/bin/env python3
"""Replay all finite checks against the supplied reference data."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json, math, os, subprocess, sys

ROOT = Path(__file__).resolve().parent
PROGRAMS = [
    ('site/verify.py', 'site.txt'),
    ('probes.py', 'probes.txt'),
    ('finite_marks.py', 'finite_marks.json'),
    ('trace_tests.py', 'trace.json'),
    ('norm.py', 'norm.json'),
    ('projective.py', 'projective.json'),
    ('moments_and_blocks.py', 'moments_and_blocks.json'),
    ('growth.py', 'growth.json'),
    ('descent.py', 'descent.json'),
    ('kernels_and_layers.py', 'kernels_and_layers.json'),
]


def compare(a, b, path):
    if type(a) is not type(b):
        raise ValueError(f'{path} changed type {type(a).__name__} / {type(b).__name__}')
    if isinstance(a, dict) and a.keys() == b.keys():
        for k in a:
            compare(a[k], b[k], f'{path}/{k}')
    elif isinstance(a, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, f'{path}/{i}')
    elif isinstance(a, float) and math.isfinite(a) and math.isfinite(b):
        if not math.isclose(a, b, rel_tol=0.0, abs_tol=2e-8):
            raise ValueError(f'{path} differs: {a} / {b}')
    elif a != b:
        raise ValueError(f'{path} differs from the reference data')


def main():
    if not __debug__ or sys.version_info < (3, 9):
        sys.exit('Use Python 3.9+ without -O.')
    environ = {**os.environ, 'PYTHONUTF8': '1', 'PYTHONHASHSEED': '0'}
    environ.pop('PYTHONOPTIMIZE', None)
    with TemporaryDirectory() as directory:
        for program, data in PROGRAMS:
            result = subprocess.run([sys.executable, '-B', str(ROOT / program)],
                                    cwd=directory, env=environ, check=True,
                                    stdout=subprocess.PIPE, encoding='utf-8')
            expected = (ROOT / 'results' / data).read_text(encoding='utf-8')
            if data.endswith('.json'):
                compare(json.loads(result.stdout), json.loads(expected), data)
            else:
                compare(result.stdout.splitlines(), expected.splitlines(), data)
            print('PASS ', program, flush=True)
    print('All ten suites reproduced the reference results.')


if __name__ == '__main__':
    main()
