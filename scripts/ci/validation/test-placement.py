#!/usr/bin/env python3
"""Verify every registered reader runs after its producer in both layouts."""
import csv
import sys
from pathlib import Path
from collections import defaultdict

root = Path(__file__).resolve().parent
clinical = 'reports-and-pgx-correctness-clinical'
reports = 'reports-and-pgx-correctness-reports'

def read(file):
    with file.open() as src:
        return [row for row in csv.reader(src, delimiter='\t') if row and not row[0].startswith('#')]

def check(plan, needs, resources):
    jobs = defaultdict(list)
    phases = {}
    original = {}
    for phase, case, shard, *_ in plan:
        jobs[phase].append(case)
        phases[case] = phase
        original[case] = shard
    if len(plan) != len(phases) or set(phases) != set(resources):
        raise ValueError('duplicate or missing case')
    for case in phases:
        declared = {p for p in resources[case] if original[p] != 'base'}
        if declared != needs[case]:
            raise ValueError('registry and validation prerequisites disagree: ' + case)
        for producer in needs[case]:
            if producer not in phases or original[case] != original[producer] or producer >= case:
                raise ValueError('reference dependency: ' + case)
            if phases[case] != phases[producer] or jobs[phases[case]].index(producer) >= jobs[phases[case]].index(case):
                raise ValueError('split dependency: ' + case)
    if clinical not in needs[reports]:
        raise ValueError('missing clinical rewrite dependency')
    order = jobs['B4']
    if reports not in order or order.index(reports) == 0 or order[order.index(reports)-1] != clinical:
        raise ValueError('clinical rewrite must directly precede reports')

    roh = 'bash-step-11-roh'
    if '32-roh-11' not in resources[roh] or jobs['B4'][-1] != roh:
        raise ValueError('ROH rewrite must follow all readers of the original timestamp')
    for c in ('acmg-sf-rules-1-reports', 'callability-2-genes'):
        if c not in order or order.index(c) >= order.index(clinical):
            raise ValueError('base report reader after mutation')
    if order.index('bash-step-09-str') <= order.index(reports):
        raise ValueError('STR visible to original report readers')


def observed(rows, expected, needs, phase):
    # These are the harness's strict-atime traces from the original jobs.
    # A writer is allowed only through a declared, ordered chain. Each
    # downstream case has to stay with that writer in the split layout.
    if [r[0] for r in rows] != expected or not rows:
        raise ValueError('missing or unexpected reference trace')
    seen = set()
    for reader, _, writers, count in rows:
        if not count.isdigit():
            raise ValueError('malformed reference trace')
        ancestors = set()
        pending = list(needs[reader])
        while pending:
            parent = pending.pop()
            if parent not in ancestors:
                ancestors.add(parent)
                pending.extend(needs[parent])
        for writer in set(writers.split(',')) - {'setup', '-'}:
            if writer not in seen:
                raise ValueError('unknown reference writer')
            if phase[writer] != phase[reader] or writer not in ancestors:
                raise ValueError('undeclared or separated writer ' + writer + ' -> ' + reader)
        seen.add(reader)
    if not any(int(row[3]) for row in rows):
        raise ValueError('reference trace recorded no reads')


if __name__ == '__main__':
    plan = read(root / 'OwnGenome-48905092164-placement.tsv')[1:]
    needs = {c: set(deps.split(',')) - {'-'} for c, _, _, deps in read(root.parent / 'e2e-case-times.tsv')}
    resources = {c: set(deps.split(',')) - {'-'} for c, _, deps in read(root / 'resources.tsv')[1:]}
    check(plan, needs, resources)
    for mutation in ('split', 'reorder', 'drop'):
        trial = [row[:] for row in plan]
        trial_needs = needs.copy()
        i = next(i for i,row in enumerate(trial) if row[1] == clinical)
        if mutation == 'split':
            trial[i][0] = 'D2'
        elif mutation == 'reorder':
            trial[i], trial[i+1] = trial[i+1], trial[i]
        else:
            trial_needs[reports] = set()
        try:
            check(trial, trial_needs, resources)
        except ValueError:
            continue
        raise AssertionError('missed planted ' + mutation)
    # Unknown names ensure the check applies beyond today's case list.
    trace = [('first','1','setup','1'), ('second','1','first','1')]
    for declared, together in ((False,False),(True,False),(False,True),(True,True)):
        try:
            observed(trace, ['first','second'],
                     {'first':set(), 'second':{'first'} if declared else set()},
                     {'first':'A1', 'second':'A1' if together else 'B4'})
        except ValueError:
            if declared and together:
                raise
        else:
            if not declared or not together:
                raise AssertionError('undeclared or separated reader passed')
    if len(sys.argv) == 3:
        ref = sys.argv[1]
        expected = sorted(r[1] for r in plan if 'Ref'+r[2] == ref)
        observed(read(Path(sys.argv[2])), expected, needs, {r[1]:r[0] for r in plan})
    elif len(sys.argv) != 1:
        raise ValueError('expected job and trace together')
    print('Registered dependencies and generic read-after-write controls passed.')
