"""Independent verification of the primary comparison specified in aging/plan.md.

Python 3.10 or later. The primary calculations use rational arithmetic.
NumPy is only needed for the descriptive year-block bootstrap.
"""
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path
import re
from statistics import mean


HERE = Path(__file__).resolve().parent
DATA = HERE / "itp"
SITES = ("TJL", "UM", "UT")
T0, EARLY, LATE = 730, 900, 1095
SEED = 20261222


def read_csv(name):
    with (DATA / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(name, rows):
    with (HERE / name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def load():
    data = read_csv("control_weight_gradient_input.csv")
    meta = read_csv("experiment_table.csv")
    refs = read_csv("itp_experiment_references.csv")
    reference_keys = {(row["cohort"], row["group"]) for row in refs}
    raw_keys, keys = set(), set()
    by_arm = defaultdict(list)
    all_rows = {}
    for rid, row in enumerate(data, 2):
        year = int(row["cohort"][1:])
        sex, site, group = row["sex"], row["site"], row["group"]
        assert sex in ("m", "f") and site in SITES
        assert row["dead"] in ("0", "1") and int(row["lifespan_days"]) > 0
        all_rows[rid] = (int(row["lifespan_days"]), int(row["dead"]))
        by_arm[year, sex, site, group].append(rid)
        if group != "Control":
            raw_keys.add((year, sex, group))
    eligible = defaultdict(dict)
    mismatches = []
    for row in meta:
        year, sex, code = int(row["cohort"][1:]), row["sex"][0], row["code"]
        assert (row["cohort"], code) in reference_keys
        assert (year, sex, code) not in keys
        keys.add((year, sex, code))
        actual = {s for s in SITES if (year, sex, s, code) in by_arm}
        reported = set(row["sites"].split(", "))
        if actual != reported:
            mismatches.append(dict(year=year, sex=sex, code=code,
                                   reported=row["sites"], actual=", ".join(sorted(actual))))
        if actual == reported == set(SITES) and row["in_analysis"] == "yes":
            month = int(re.search(r"\d+", row["starting_age_months"])[0])
            # Round to nearest whole day with integer arithmetic.
            start = (1461*month+24)//48
            assert start < T0
            eligible[year, sex][code] = start
    assert raw_keys == keys and len(keys) == 182
    write_csv("site_mismatches.csv", mismatches)
    return all_rows, by_arm, eligible


def risk_profile(observations):
    """Sorted times and tied death counts. Same-day censors remain at risk."""
    times = sorted(age for age, _ in observations)
    deaths = Counter(age for age, dead in observations if dead)
    assert times
    return times, deaths


def expected_minus_observed(target, control, stop):
    ta, da = target
    tb, db = control
    residual, variance = F(0), F(0)
    for age in da.keys() | db.keys():
        if age > stop:
            continue
        a = len(ta) - bisect_left(ta, age)
        b = len(tb) - bisect_left(tb, age)
        n, d = a+b, da[age]+db[age]
        if a and b and n > d:
            residual += F(a*db[age] - b*da[age], n)
            variance += F(a*b*d*(n-d), n*n*(n-1))
    return residual, variance


def area(profile, stop=LATE):
    """Full width less time lost to each jump in the estimated death CDF."""
    times, deaths = profile
    survival, lost = F(1), F(0)
    for age in sorted(deaths):
        if age >= stop:
            break
        at_risk = len(times) - bisect_left(times, age)
        jump = survival * F(deaths[age], at_risk)
        lost += jump * (stop - max(age, T0))
        survival -= jump
    # A positive tail strictly before the horizon is carried flat.
    flat = times[-1] < stop and survival > 0
    return stop - T0 - lost, flat


def rank_stat(parts):
    numerator = sum(a for a, _ in parts)
    variance = sum(v for _, v in parts)
    # z |z| is strictly increasing in z. This avoids square roots and
    # gives exact ties even for different rational numerators/variances.
    return numerator * abs(numerator) / variance if variance else F(0)


def bounds(weights, rows):
    """Endpoint assignments after netting all coefficients by original row."""
    lower, upper = F(0), F(0)
    movable = 0
    for rid, w in weights.items():
        if not w:
            continue
        age, dead = rows[rid]
        seen = max(0, min(age, LATE)-T0)
        full = seen if dead else LATE-T0
        lower += min(w*seen, w*full)
        upper += max(w*seen, w*full)
        movable += int(seen < full)
    return lower, upper, movable


def bootstrap(year_diffs):
    import numpy as np
    values = np.asarray([float(v) for v in year_diffs])
    generator = np.random.Generator(np.random.PCG64(SEED))
    draws = generator.choice(values, size=(20_000, len(values)), replace=True)
    return np.quantile(draws.mean(axis=1), [.025, .975], method="linear").tolist()


def run():
    rows, arms, candidates = load()
    years = sorted({year for year, _ in candidates})
    assert all((y, s) in candidates for y in years for s in "fm")
    flat_profiles, retained = set(), set()
    uses = Counter()

    @lru_cache(None)
    def cohort(key):
        year, sex, site, group, start = key
        ids = tuple(i for i in arms[year, sex, site, group] if rows[i][0] >= start)
        retained.update(ids)
        profile = risk_profile([rows[i] for i in ids])
        value, flat = area(profile)
        if flat:
            flat_profiles.add(key)
        return ids, profile, value

    results, net = [], defaultdict(F)
    per_year = defaultdict(list)
    breakdown = defaultdict(list)
    tie_counts = Counter()
    contributions = []
    for (year, sex), options in sorted(candidates.items()):
        codes = sorted(options)
        comparisons = {}
        for code in codes:
            for site in SITES:
                key = (year, sex, site)
                exposed = key + (code, options[code])
                baseline = key + ("Control", options[code])
                uses.update((exposed, baseline))
                it, pt, mt = cohort(exposed)
                ic, pc, mc = cohort(baseline)
                comparisons[code, site] = {
                    EARLY: expected_minus_observed(pt, pc, EARLY),
                    LATE: expected_minus_observed(pt, pc, LATE),
                    "value": mt-mc, "target": it, "control": ic,
                }
        for held in SITES:
            training = [site for site in SITES if site != held]
            chosen = {}
            for day in (EARLY, LATE):
                score = {c: rank_stat([comparisons[c, s][day] for s in training])
                         for c in codes}
                selected = max(codes, key=score.get)
                chosen[day] = selected
                tie_counts[day] += int(sum(v == score[selected] for v in score.values()) > 1)
            early, late = [comparisons[chosen[t], held] for t in (EARLY, LATE)]
            diff = late["value"] - early["value"]
            per_year[year].append((early["value"], late["value"], diff,
                                   chosen[EARLY] == chosen[LATE]))
            for key in (("sex", sex), ("site", held),
                        ("period", "2004-2014" if year < 2015 else "2015-2021")):
                breakdown[key].append(per_year[year][-1])
            results.append(dict(year=year, sex=sex, held=held, n_codes=len(codes),
                                early=chosen[EARLY], late=chosen[LATE],
                                early_days=float(early["value"]), late_days=float(late["value"]),
                                late_minus_early=float(diff)))
            for sign, comparison in ((-1, early), (1, late)):
                for factor, side in ((sign, "target"), (-sign, "control")):
                    ids = comparison[side]
                    coeff = F(factor, len(years)*2*len(SITES)*len(ids))
                    contributions.extend((idx, coeff) for idx in ids)
                    for idx in ids:
                        net[idx] += coeff

    assert all(len(per_year[y]) == 6 for y in years)
    yearly = {y: tuple(mean(part) for part in zip(*per_year[y])) for y in years}
    annual_rows = [dict(year=y, early_days=float(e), late_days=float(l),
                        late_minus_early=float(d), matches=int(6*match))
                   for y, (e, l, d, match) in yearly.items()]
    early, late, delta, agreement = [mean(v) for v in zip(*yearly.values())]
    assert delta == late - early and sum(net.values()) == 0
    for omitted in years:
        breakdown["omit", str(omitted)] = [row for y in years if y != omitted
                                           for row in per_year[y]]
    by_group = []
    for (kind, group), values in sorted(breakdown.items()):
        e, l, d, same = [mean(v) for v in zip(*values)]
        by_group.append(dict(kind=kind, group=group, decisions=len(values),
                             matches=int(same*len(values)), early_days=float(e),
                             late_days=float(l), late_minus_early=float(d)))
    lo, hi, censored = bounds(net, rows)
    # Verify attainment by re-evaluating all separate terms on each endpoint.
    for endpoint, direction in ((lo, -1), (hi, 1)):
        value = F(0)
        for idx, coeff in contributions:
            age, dead = rows[idx]
            day = LATE if not dead and direction * net[idx] > 0 else age
            value += coeff * max(0, min(day, LATE) - T0)
        assert value == endpoint
    summary = dict(
        total_rows=len(rows), original_events=sum(dead for _, dead in rows.values()),
        retained_unique_rows=len(retained),
        retained_events=sum(rows[idx][1] for idx in retained),
        eligible_sex_specific_groups=sum(map(len, candidates.values())),
        years=years, site_comparisons=len(results),
        primary_early=float(early), primary_late=float(late),
        primary_late_minus_early=float(delta),
        matches=int(len(results)*agreement), top_score_ties=dict(tie_counts),
        year_bootstrap_95=bootstrap([yearly[y][2] for y in years]),
        net_nonzero_rows=sum(bool(v) for v in net.values()),
        influential_censored_rows=censored,
        fixed_choice_lower=float(lo), fixed_choice_upper=float(hi),
        fixed_choice_lower_exact=str(lo), fixed_choice_upper_exact=str(hi),
        profiles=len(uses), profile_uses=sum(uses.values()),
        flat_tail_unique_profiles=len(flat_profiles),
        flat_tail_uses=sum(uses[p] for p in flat_profiles),
        flat_tail_keys=sorted(flat_profiles),
    )
    write_csv("annual.csv", annual_rows)
    write_csv("groups.csv", by_group)
    write_csv("held_out.csv", results)
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    for row in annual_rows:
        print(row["year"], f'{row["late_minus_early"]:.6f}', row["matches"])


def sanity_checks():
    # At a tied event day the two censors/deaths remain in the risk set.
    p = risk_profile([(700, 1), (700, 0), (800, 1), (1200, 0)])
    assert area(p) == (70*F(3,4) + 295*F(3,8), False)
    assert area(risk_profile([(730, 0), (900, 0)])) == (365, True)
    assert area(risk_profile([(700, 1)])) == (0, False)
    assert area(risk_profile([(1095, 1)])) == (365, False)
    q = risk_profile([(700, 1), (700, 1)])
    # day 700: a=4, b=2, d=3, observed in target = 1
    assert expected_minus_observed(p, q, 700) == (F(1), F(2, 5))
    assert expected_minus_observed(p, q, 699) == (0, 0)
    assert rank_stat([(F(0), F(0))]) == 0
    assert bounds({1: F(0)}, {1: (850, 0)}) == (0, 0, 0)


if __name__ == "__main__":
    sanity_checks()
    run()
