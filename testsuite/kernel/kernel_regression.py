#!/usr/bin/env python3
"""Regression test of the Fortran kernel against a stored reference.

Workflow
  1. Build the kernel before a change and store reference outputs:
       python3 testsuite/kernel/kernel_regression.py reference --binary bin/linretrace --store /tmp/lrtc_ref
  2. Rebuild after the change and compare:
       python3 testsuite/kernel/kernel_regression.py compare --binary bin/linretrace --store /tmp/lrtc_ref

The store holds the generated inputs (store/inputs), the reference outputs
(store/reference) and the runs of 'compare' (store/runs). By default the
comparison is bitwise; --rtol relaxes it. Cases marked 'changes-by-design'
are reported but do not fail. Exit status 0 only if no 'identical' case differs.

Options
  --cases PATTERN   run only cases whose name or tags contain PATTERN (repeatable)
  --mpirun CMD      launcher for an MPI build, e.g. "mpirun -np 3"
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kernel_cases as kc  # noqa: E402


def _select(patterns):
    sel = kc.cases()
    if patterns:
        sel = [c for c in sel if any(p in c['name'] or p in c['tags'] for p in patterns)]
    return sel


def cmd_reference(a):
    store = Path(a.store)
    inputs = kc.build_inputs(store / 'inputs')
    refdir = store / 'reference'
    refdir.mkdir(parents=True, exist_ok=True)
    failed = 0
    for c in _select(a.cases):
        rc, out, log = kc.run_case(a.binary, c, inputs, store / 'refruns' / c['name'], a.mpirun)
        if rc != 0 or not out.exists():
            failed += 1
            print(f'ERROR {c["name"]}: kernel failed (see {log})')
            continue
        shutil.copy(out, refdir / f'{c["name"]}.hdf5')
        print(f'REF   {c["name"]}')
    (store / 'manifest.json').write_text(json.dumps(
        dict(binary=str(Path(a.binary).resolve()), mpirun=a.mpirun,
             created=time.strftime('%Y-%m-%d %H:%M:%S')), indent=2))
    return 1 if failed else 0


def cmd_compare(a):
    store = Path(a.store)
    inputs = kc.build_inputs(store / 'inputs')
    nfail = nexp = 0
    for c in _select(a.cases):
        ref = store / 'reference' / f'{c["name"]}.hdf5'
        if not ref.exists():
            print(f'SKIP  {c["name"]}: no reference')
            continue
        rc, out, log = kc.run_case(a.binary, c, inputs, store / 'runs' / c['name'], a.mpirun)
        if rc != 0 or not out.exists():
            nfail += 1
            print(f'FAIL  {c["name"]}: kernel failed (see {log})')
            continue
        ok, lines, worst = kc.compare_h5(ref, out, rtol=a.rtol, atol=a.atol)
        if ok:
            print(f'PASS  {c["name"]}  (max rel dev {worst:.1e})')
        elif c['expect'] == 'changes-by-design':
            nexp += 1
            print(f'DIFF  {c["name"]}  expected: semantics changed by design (max rel dev {worst:.1e})')
        else:
            nfail += 1
            print(f'FAIL  {c["name"]}')
            print('\n'.join(lines[:a.maxlines]))
    print(f'\n{nfail} failed, {nexp} expected differences')
    return 1 if nfail else 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='cmd', required=True)
    for name in ('reference', 'compare'):
        s = sub.add_parser(name)
        s.add_argument('--binary', required=True)
        s.add_argument('--store', required=True)
        s.add_argument('--cases', action='append', default=[])
        s.add_argument('--mpirun', default=None)
        if name == 'compare':
            s.add_argument('--rtol', type=float, default=0.0)
            s.add_argument('--atol', type=float, default=0.0)
            s.add_argument('--maxlines', type=int, default=15)
    a = p.parse_args(argv)
    return cmd_reference(a) if a.cmd == 'reference' else cmd_compare(a)


if __name__ == '__main__':
    sys.exit(main())
