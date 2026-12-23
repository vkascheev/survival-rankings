"""Exploratory checks after the locked comparison. Run after screen.py."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import fmean
import sys
from screen import HERE, SITES, load, km, histogram, compare_group, score, write, uncertainty


def main(root):
    arms, ids, raw = load(root)
    output = HERE/'results'
    with (output/'folds.csv').open(encoding='utf8') as f:
        folds = list(csv.DictReader(f))
    tab = []
    for label in ('lr730','lr900','lr1095','surv900','area900','area1095','min1095'):
        uplift = [float(r[label])-float(r['random']) for r in folds]
        delta = [float(r['lr1095'])-float(r[label]) for r in folds]
        years = sorted({r['cohort'] for r in folds})
        limits = uncertainty({y:fmean(d for d,r in zip(delta,folds) if r['cohort']==y) for y in years})
        tab.append(dict(method=label, mean=fmean(float(r[label]) for r in folds),
                        over_random=fmean(uplift), improved=sum(x>0 for x in uplift),
                        below_control=sum(float(r[label])<0 for r in folds),
                        late_minus_rule=fmean(delta), q025=limits[0],q975=limits[1],
                        loss_above20=sum(x>20 for x in delta),gain_above20=sum(x < -20 for x in delta),
                        worst_loss=max(delta),best_gain=-min(delta)))
    write(output,'alternatives.csv',tab)

    # Keep only codes present in both sexes, aggregating the training logrank
    # numerators and variances over the four strata. Evaluate mean and minimum
    # performance across sexes in the held-out site.
    results, bysex = [], []
    for year in years:
        measures = {}
        for sex in ('m','f'):
            for g, (age, eligible, three_sites) in arms[year,sex].items():
                if not eligible or not three_sites:
                    continue
                for site in SITES:
                    records = [[i for i in ids[(year,sex,a,site)] if raw[i][0]>=round(age*365.25/12)]
                               for a in (g,'Control')]
                    m = compare_group(*records,raw,1095)
                    m['tail'] = m['area1095']-m['area900']
                    measures[sex,g,site] = m
        common = sorted(g for sx,g,st in measures if sx=='m' and st==SITES[0]
                        and ('f',g,st) in measures)
        assert len(common)>=2
        for site in SITES:
            z = dict(cohort=year,site=site,codes=len(common))
            for day in (730,900,1095):
                scores = {g:score([measures[sex,g,s]['lr'+str(day)] for sex in ('m','f')
                                   for s in SITES if s!=site]) for g in common}
                winner = min(scores, key=lambda g:(-scores[g],g))
                z['pick'+str(day)] = winner
                wins = [measures[sex,winner,site]['area1095'] for sex in ('m','f')]
                z['mean'+str(day)] = fmean(wins)
                z['min'+str(day)] = min(wins)
            z['loss'] = z['mean1095']-z['mean900']
            results.append(z)
        for row in [r for r in folds if r['cohort']==year]:
            sex, site = row['sex'], row['site']
            vals = {t:measures[sex,row['pick_lr'+str(t)],site] for t in (730,900,1095)}
            diff = {k:vals[1095][k]-vals[900][k] for k in ('area900','tail','area1095')}
            assert abs(diff['area1095']-float(row['loss']))<1e-8
            bysex.append(dict(cohort=year,sex=sex,site=site,**diff))
    write(output,'joint_sexes.csv',results)
    write(output,'windows.csv',bysex)
    print('joint sexes',len(results),'agreement',sum(r['pick900']==r['pick1095'] for r in results))
    print({k:round(fmean(r[k] for r in results),5)
           for k in ('mean730','mean900','mean1095','min900','min1095','loss')})
    print('late minus early before and after day 900',
          [round(fmean(r[k] for r in bysex),6) for k in ('area900','tail','area1095')])


if __name__ == '__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'itp')
