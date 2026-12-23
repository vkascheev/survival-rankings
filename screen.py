"""A held-out site screen of existing ITP survival records, not a treatment model."""
import csv
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean
from hashlib import sha256
from math import sqrt, fsum
import random
import re
import sys

HERE = Path(__file__).resolve().parent
SITES = ('TJL', 'UM', 'UT')
FILES = {
    'control_weight_gradient_input.csv': '0a2278fe215e37c15ec6700daf25b440d8f6820d65bbd290ee041216b2fab038',
    'experiment_table.csv': 'ef52c4cf07335aac22f0e33fa2158b96352e5fbfc1f97d1367ca10e82d286cc5',
    'itp_experiment_references.csv': 'bfa9557d5762baa6a2f5d485f267ee116f72c9e3dbe0582f38e0947aa58b0546',
}


def read(root, name):
    path = root/name
    if sha256(path.read_bytes()).hexdigest() != FILES[name]:
        raise ValueError('Check the input revision: '+name)
    with path.open(encoding='utf8', newline='') as f:
        yield from csv.DictReader(f)


def write(out, name, rows):
    with (out/name).open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def load(root):
    arms = defaultdict(dict)
    for row in read(root, 'experiment_table.csv'):
        months = int(re.match(r'\d+', row['starting_age_months'])[0])
        key = (row['cohort'], row['sex'][0])
        arms[key][row['code']] = (months, row['in_analysis'] == 'yes',
                                  set(row['sites'].split(', ')) == set(SITES))
    refs = {(r['cohort'], r['group']) for r in read(root, 'itp_experiment_references.csv')}
    raw = {}
    ids = defaultdict(list)
    for i, row in enumerate(read(root, 'control_weight_gradient_input.csv')):
        t, dead = int(row['lifespan_days']), int(row['dead'])
        assert t > 0 and dead in (0, 1)
        raw[i] = (t, dead)
        ids[(row['cohort'], row['sex'], row['group'], row['site'])].append(i)
    for (cohort, sex), groups in arms.items():
        for name in list(groups):
            assert (cohort, name) in refs, (cohort, name)
            if not all(ids.get((cohort, sex, name, site)) for site in SITES):
                del groups[name]
                continue
            for site in SITES:
                assert ids[(cohort, sex, name, site)]
                assert ids[(cohort, sex, 'Control', site)]
    return arms, ids, raw


def histogram(records):
    """At each termination day store the death count and total leaving."""
    counts = defaultdict(lambda: [0, 0])
    for t, event in records:
        counts[t][0] += event
        counts[t][1] += 1
    return counts


def km(hist, end, left=730):
    n = sum(v[1] for v in hist.values())
    if not n:
        raise ValueError('empty risk set')
    p, area, last = 1., 0., left
    for day in sorted(hist):
        if day > end:
            break
        deaths, exit_count = hist[day]
        if day > left:
            area += p*(day-last)
            last = day
        p *= (n-deaths)/n
        n -= exit_count
    area += p*(end-last)
    extension = max(hist) < end and p > 0.
    return area, p, extension


def logrank(a, b, end):
    """Signed score (treatment survives longer is positive) and null variance."""
    m = sum(x[1] for x in a.values())
    n = sum(x[1] for x in b.values())
    u, v = [], []
    for day in sorted(a.keys() | b.keys()):
        if day > end:
            break
        da, da_out = a.get(day, (0, 0))
        db, db_out = b.get(day, (0, 0))
        d, total = da+db, m+n
        if total > 1 and d:
            u.append((m*db-n*da)/total)
            v.append(m*n*d*(total-d)/(total*total*(total-1)))
        m -= da_out
        n -= db_out
    return fsum(u), fsum(v)


def score(stats):
    variance = fsum(v for u, v in stats)
    return fsum(u for u, v in stats)/sqrt(variance) if variance else 0.


def compare_group(treatment, controls, raw, end):
    a, b = (histogram(raw[i] for i in g) for g in (treatment, controls))
    res = {'members': (treatment, controls)}
    for horizon in (730, 900, 1095):
        res['lr'+str(horizon)] = logrank(a, b, horizon)
    for horizon in set((900, 1095, end)):
        x, y = km(a, horizon), km(b, horizon)
        res['area'+str(horizon)] = x[0]-y[0]
        res['surv'+str(horizon)] = x[1]-y[1]
        res['extended'+str(horizon)] = int(x[2])+int(y[2])
    return res


def rank(training):
    scores = {}
    for label in ('lr730', 'lr900', 'lr1095'):
        scores[label] = score([r[label] for r in training])
    for label in ('area900', 'area1095', 'surv900'):
        scores[label] = fmean(r[label] for r in training)
    scores['min1095'] = min(r['area1095'] for r in training)
    return scores


def change_coeff(coeff, members, sign):
    for group, direction in zip(members, (sign, -sign)):
        step = direction/len(group)
        for i in group:
            coeff[i] += step


def bounds(coeff, raw, end=1095):
    lower, upper = [], []
    for i, w in coeff.items():
        time, event = raw[i]
        lo = max(0, min(time, end)-730)
        hi = lo if event else end-730
        lower.append(w*(lo if w >= 0 else hi))
        upper.append(w*(hi if w >= 0 else lo))
    return fsum(lower), fsum(upper)


def annual(rows):
    series = defaultdict(list)
    for row in rows:
        series[row['cohort']].append(row['loss'])
    return {year: fmean(values) for year, values in sorted(series.items())}


def uncertainty(years):
    data = list(years.values())
    rng = random.Random(20261222)
    samples = sorted(fmean(rng.choices(data, k=len(data))) for _ in range(20000))

    def quantile(p):
        j = (len(samples)-1)*p
        i = int(j)
        return samples[i]+(j-i)*(samples[i+1]-samples[i])
    omit = [fmean(data[:i]+data[i+1:]) for i in range(len(data))]
    return quantile(.025), quantile(.975), min(omit), max(omit)

def run(inputs, variant='main', out=None):
    arms, ids, raw = inputs
    end = 1000 if variant == 'end1000' else 1095
    rows, checks = [], []
    coefs = defaultdict(float)
    for (year, sex), group in sorted(arms.items()):
        estimates = {}
        for code, (months, eligible, all_sites) in sorted(group.items()):
            if not all_sites and variant != 'raw':
                continue
            if not eligible and variant not in ('includeUA','raw'):
                continue
            if (variant == 'start12' and months > 12) or (variant == 'start9' and months > 9):
                continue
            entry = {'all': 0, 'day42': 42}.get(variant, round(months*365.25/12))
            estimates[code] = {}
            for site in SITES:
                chosen = [[i for i in ids[(year, sex, label, site)] if raw[i][0] >= entry]
                          for label in [code, 'Control']]
                s = compare_group(*chosen, raw, end)
                estimates[code][site] = s
                checks.append(dict(cohort=year, sex=sex, site=site, code=code, start=entry,
                                   treated=len(chosen[0]), control=len(chosen[1]),
                                   extrapolated=s['extended'+str(end)], extrap900=s['extended900']))
        if len(estimates) < 2:
            continue
        for site in SITES:
            trained = {code: rank([e[s] for s in SITES if s != site]) for code, e in estimates.items()}
            evals = {code: e[site]['area'+str(end)] for code, e in estimates.items()}
            row = dict(cohort=year, sex=sex, site=site, arms=len(evals), random=fmean(evals.values()),
                       best=max(evals.values()))
            for label in next(iter(trained.values())):
                winner = min(trained, key=lambda d: (-trained[d][label], d))
                row[label] = evals[winner]
                row['pick_'+label] = winner
            late, early = row['pick_lr1095'], row['pick_lr900']
            row['same'] = int(late == early)
            row['loss'] = row['lr1095']-row['lr900']
            local = defaultdict(float)
            for winner, sign in [(late, 1), (early, -1)]:
                change_coeff(local, estimates[winner][site]['members'], sign)
            row['lower'], row['upper'] = bounds(local, raw, end)
            rows.append(row)
            for i, w in local.items():
                coefs[i] += w
    yrs = annual(rows)
    assert all(sum(r['cohort'] == y for r in rows) == 6 for y in yrs)
    lo, hi, lom, him = uncertainty(yrs)
    f_lo, f_hi = (v/len(rows) for v in bounds(coefs, raw, end))
    summary = dict(variant=variant, folds=len(rows), years=len(yrs), agree=sum(r['same'] for r in rows),
                   loss=fmean(yrs.values()), q025=lo, q975=hi, loo_min=lom, loo_max=him,
                   finite_low=f_lo, finite_high=f_hi, extrap=sum(s['extrapolated'] for s in checks),
                   extrap900=sum(s['extrap900'] for s in checks))
    for label in ('random','lr730','lr900','lr1095','area900','area1095','surv900','min1095','best'):
        summary[label] = fmean(r[label] for r in rows)
    if out and variant=='main':
        write(out,'folds.csv',rows)
        write(out,'eligibility.csv',checks)
        stats = []
        for label, group in [('all', rows)]+[(x, [r for r in rows if x in (r['cohort'], r['site'], r['sex'])])
                                             for x in [*yrs, *SITES, 'm','f']]+[
                             ('early',[r for r in rows if r['cohort'] <= 'C2014']),
                             ('late',[r for r in rows if r['cohort'] > 'C2014'])]:
            stats.append(dict(block=label, folds=len(group), same=sum(r['same'] for r in group),
                              **{k:fmean(r[k] for r in group) for k in
                                 ('loss','lr730','lr900','lr1095','random','area900','area1095','surv900','min1095','best')}))
        write(out,'blocks.csv',stats)
    return summary


def main():
    root = Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'itp'
    inputs = load(root)
    output = HERE/'results'
    output.mkdir(exist_ok=True)
    summaries = []
    for name in ('main','end1000','all','start12','day42','start9','includeUA','raw'):
        row = run(inputs, name, output)
        print(name, ' '.join(f'{k}={v:.4f}' for k, v in row.items()
                             if k in ('loss','lr900','lr1095','finite_low','finite_high','agree','extrap')),
              flush=True)
        summaries.append(row)
    write(output,'scenarios.csv',summaries)


if __name__ == '__main__':
    main()
