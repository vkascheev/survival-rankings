"""Verify the two survival-record exports and the independent result, if present."""
import base64
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import re
import sys
from screen import read, HERE, SITES


def audit(root):
    import openpyxl
    file = root/'ITP_bodyweight_all_cohorts.xlsx'
    raw = file.read_bytes() if file.is_file() else base64.b64decode((root/'workbook.b64').read_bytes())
    if sha256(raw).hexdigest() != 'bad1d2113547c2b69296be90717145ef4fbc0edd56e0b51fc8e2046cd58a7e9e':
        raise ArithmeticError('workbook revision mismatch')
    data = openpyxl.load_workbook(BytesIO(raw), read_only=True, data_only=True)
    it = iter(data.active.values)
    columns = list(next(it))
    def fields(r):
        return (r['cohort'], r['site'], r['sex'][0].lower(), r['group'],
                int(r['lifespan_days']), int(r['dead']))
    base = Counter(fields(r) for r in read(root, 'control_weight_gradient_input.csv'))
    workbook = Counter()
    unique = set()
    starts = defaultdict(set)
    seen = defaultdict(set)
    statuses = Counter()
    for vals in it:
        r = dict(zip(columns, vals))
        key = fields(r)
        workbook[key] += 1
        unique.add((*key[:3],r['id']))
        study = (r['cohort'], r['sex'][0].lower(), r['group'])
        starts[study].add(r['age_initiation'])
        seen[study].add(r['site'])
        statuses[(r['status'],r['dead'])] += 1
    data.close()
    print('workbook, CSV, unique composite IDs', sum(workbook.values()), sum(base.values()), len(unique))
    print('event coding', dict(statuses))
    print('unmatched record multiplicities', sum((base-workbook).values()),sum((workbook-base).values()))
    if base != workbook or len(unique) != sum(workbook.values()):
        raise ArithmeticError('reconcile before release')
    for row in read(root, 'experiment_table.csv'):
        study = (row['cohort'], row['sex'][0], row['code'])
        start = int(re.match(r'\d+', row['starting_age_months'])[0])
        ages = set(int(re.match(r'\d+', str(value))[0]) for value in starts[study])
        if ages != {start}:
            print('different entry ages', study, ages, start)
        if set(row['sites'].split(', ')) != seen[study]:
            print('site mismatch', study, row['sites'], 'actual', ', '.join(sorted(seen[study])))


def compare():
    alt = HERE/'held_out.csv'
    if not alt.is_file():
        return
    with alt.open(encoding='utf8') as f:
        expected = {('C'+r['year'], r['sex'], r['held']):r for r in csv.DictReader(f)}
    errors = []
    with (HERE/'results'/'folds.csv').open(encoding='utf8') as f:
        for r in csv.DictReader(f):
            s = expected.pop((r['cohort'],r['sex'],r['site']))
            if (r['pick_lr900'],r['pick_lr1095']) != (s['early'],s['late']):
                raise ArithmeticError('different choice')
            errors.append(abs(float(r['loss'])-float(s['late_minus_early'])))
    if expected or len(errors)!=96 or max(errors)>1e-9:
        raise ArithmeticError('different held-out evaluations')
    print('identical choices', len(errors), 'maximum absolute difference in days', max(errors))


if __name__ == '__main__':
    audit(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'itp')
    compare()
