"""Sharp bounds for the final, reported windowed KM contrast on an integer age grid.

A cutoff sees which animals are still under follow-up, not their future outcomes.
This is an audit of decisions in existing records, not a protocol for experiments.
"""
from bisect import bisect_right
from fractions import Fraction as F
from pathlib import Path
from statistics import fmean, median
import csv
import sys
from screen import SITES, HERE, histogram, load, write

L, H = 730, 1095


class Curve:
    def __init__(self, records):
        data = histogram(records)
        n = sum(v[1] for v in data.values())
        if not n:
            raise ValueError('empty arm')
        p, a, last = F(1), F(0), L
        self.days, self.states = [], []
        for t in sorted(data):
            d, out = data[t]
            if t > L:
                a += (t-last)*p
                last = t
            p *= F(n-d, n)
            n -= out
            self.days.append(t)
            self.states.append((a, p, n, last))
        self.initial = (F(0), F(1), len(records), L)

    def at(self, t):
        if not L <= t <= H:
            raise ValueError(t)
        j = bisect_right(self.days,t)-1
        a, p, n, last = self.initial if j < 0 else self.states[j]
        return a+(t-last)*p, p, n


def state(curves, day):
    return {g: [(a.at(day), c.at(day)) for a,c in pairs] for g,pairs in curves.items()}


def local_gap(left, right, rem, shared=True):
    """Maximum eventual advantage of left over right within one stratum."""
    (a, u, na), (c, v, nc) = left
    (b, w, nb), (d, x, nd) = right
    first = min(1,rem)
    # No subjects left means the predeclared flat extension is determined.
    total = a-b-c+d+rem*u-(first if nb else rem)*w
    if shared:
        if nc != nd:
            raise ValueError('control risk sets must coincide after both entries')
        coef = x-v
        total += (rem if coef >= 0 or not nc else first)*coef
    else:
        # Conservative alternative: allow incompatible futures for the same control.
        total += rem*x-(first if nc else rem)*v
    return total


def best(st, day, shared=True):
    """Return a minimax choice and the worst gap, with alphabetical tie breaking."""
    rem = H-day
    answers = []
    for candidate, own in st.items():
        worst = F(0)
        tie_lost = False
        for other, alt in st.items():
            if candidate == other:
                continue
            if len(alt) != len(own) or not own:
                raise ValueError('strata mismatch')
            gap = sum(local_gap(a,b,rem,shared) for a,b in zip(alt,own))/len(own)
            if gap == 0 and other < candidate:
                tie_lost = True
            worst = max(worst,gap)
        answers.append((worst, tie_lost and worst == 0, candidate))
    return min(answers)


def cutoffs(curves, budgets=(0,5,10,20), shared=True):
    """Bisection is valid since the set of feasible completions only shrinks."""
    seen = {}

    def at(day):
        if day not in seen:
            seen[day] = best(state(curves,day),day,shared)
        return seen[day]

    def safe(day, amount):
        regret, loses, _ = at(day)
        return regret <= amount and (amount > 0 or not loses)

    finish = at(H)[2]
    full = state(curves,H)
    final = {g:sum(a[0]-c[0] for a,c in pairs)/len(pairs) for g,pairs in full.items()}
    if finish != min(final,key=lambda g:(-final[g],g)):
        raise ArithmeticError('wrong final choice')
    ans = []
    for amount in budgets:
        low, high = L-1, H
        while high-low > 1:
            mid = (high+low)//2
            if safe(mid,amount):
                high = mid
            else:
                low = mid
        if not safe(high,amount) or (high>L and safe(high-1,amount)):
            raise ArithmeticError('invalid threshold')
        bound, _, pick = at(high)
        loss = final[finish]-final[pick]
        if not 0 <= loss <= bound <= amount or (not amount and pick != finish):
            raise ArithmeticError('guarantee exceeded')
        ans.append(dict(budget=amount, day=high, saved=H-high, bound=float(bound),
                        pick=pick, final=finish, training_loss=float(loss),
                        bound900=float(at(900)[0]), locked900=int(safe(900,amount))))
    return ans


def curves_by_year(inputs):
    arms,ids,raw = inputs
    cache = {}

    def curve(year,sex,g,site,start):
        key = (year,sex,g,site,start)
        if key not in cache:
            cache[key] = Curve([raw[i] for i in ids[key[:-1]] if raw[i][0]>=start])
        return cache[key]

    for year in sorted({y for y,_ in arms}):
        data = {}
        for sex in ('m','f'):
            menu = {}
            for g,(months,eligible,sites) in arms[year,sex].items():
                if not eligible or not sites:
                    continue
                entry = round(months*365.25/12)
                if entry > L:
                    raise ValueError('late entry')
                menu[g] = {s:(curve(year,sex,g,s,entry),curve(year,sex,'Control',s,entry)) for s in SITES}
            data[sex] = menu
        if min(map(len,data.values())) >= 2:
            yield year,data

def run(root):
    output=HERE/'results'
    with (output/'folds.csv').open(encoding='utf8') as f:
        expected={(r['cohort'],r['sex'],r['site']):r for r in csv.DictReader(f)}
    entries=[]
    for year,data in curves_by_year(load(root)):
        for sex in ('f','m','both'):
            sx = ('m','f') if sex=='both' else (sex,)
            codes = sorted(set.intersection(*(set(data[x]) for x in sx)))
            for held in (*SITES,'none'):
                strata = [(x,site) for x in sx for site in SITES if site!=held]
                curves = {g:[data[x][g][site] for x,site in strata] for g in codes}
                plans = cutoffs(curves)
                if sex!='both' and held!='none':
                    plain = cutoffs(curves,(0,),shared=False)[0]
                    if plain['day'] < plans[0]['day']:
                        raise ArithmeticError('coupling made a certificate later')
                    if plans[0]['final'] != expected[year,sex,held]['pick_area1095']:
                        raise ArithmeticError('does not match original KM analysis')
                else:
                    plain=None

                def outcome(g):
                    pairs=[data[x][g][held] for x in sx]
                    return sum(a.at(H)[0]-c.at(H)[0] for a,c in pairs)/len(sx)

                for p in plans:
                    diff = float(outcome(p['final'])-outcome(p['pick'])) if held!='none' else ''
                    entries.append(dict(cohort=year, sex=sex, holdout=held, groups=len(codes),
                                        **p, test_loss=diff,
                                        uncoupled_day=plain['day'] if plain and not p['budget'] else ''))
    write(output,'locks.csv',entries)
    summary=[]
    for joint in (False,True):
        for all_sites in (False,True):
            for budget in (0,5,10,20):
                block=[r for r in entries if (r['sex']=='both')==joint and (r['holdout']=='none')==all_sites
                       and r['budget']==budget]
                ahead=[r['saved'] for r in block]
                summary.append(dict(joint_sexes=joint,all_sites=all_sites,budget=budget,n=len(block),
                                    min_days=min(ahead),median_days=median(ahead),max_days=max(ahead),
                                    mean_days=fmean(ahead),ready900=sum(r['locked900'] for r in block),
                                    ready1000=sum(r['day']<=1000 for r in block),
                                    mean_training_loss=fmean(r['training_loss'] for r in block),
                                    changed=sum(r['pick']!=r['final'] for r in block),
                                    mean_test_loss='' if all_sites else fmean(r['test_loss'] for r in block)))
    write(output,'locks_summary.csv',summary)
    print('checked',len(entries),'certificates')


if __name__ == '__main__':
    run(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'itp')
