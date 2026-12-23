"""Independent daily scan of locked decisions. No dependency on lock.py or screen.py.

Run in this directory
    python lock_audit.py itp
"""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from math import lcm
from pathlib import Path
from statistics import mean, median
import csv
import itertools
import re
import sys

HERE = Path(__file__).resolve().parent
CENTERS = ("TJL", "UM", "UT")
START, STOP = 730, 1095
GRID = range(START, STOP + 1)
BUDGETS = (0, 5, 10, 20)


def table(path, digest=None):
    if digest and sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unrecognized input file {path}")
    with path.open(encoding="utf8", newline="") as source:
        yield from csv.DictReader(source)


def read_inputs(folder):
    data, menus = defaultdict(list), defaultdict(dict)
    for r in table(folder / "control_weight_gradient_input.csv",
                   "0a2278fe215e37c15ec6700daf25b440d8f6820d65bbd290ee041216b2fab038"):
        data[r["cohort"], r["sex"], r["site"], r["group"]].append(
            (int(r["lifespan_days"]), int(r["dead"])))
    for r in table(folder / "experiment_table.csv",
                   "ef52c4cf07335aac22f0e33fa2158b96352e5fbfc1f97d1367ca10e82d286cc5"):
        year, sx, arm = r["cohort"], r["sex"][0], r["code"]
        if not (r["in_analysis"] == "yes" and set(r["sites"].split(", ")) == set(CENTERS)):
            continue
        if not all((year, sx, site, arm) in data for site in CENTERS):
            continue
        months = int(re.findall("[0-9]+", r["starting_age_months"])[0])
        entry = round(Fraction(months * 1461, 48))
        assert 0 < entry <= START
        menus[year, sx][arm] = entry
    return data, menus


def full_sample(records):
    """Unconditional post-event KM at each integer age and last known exit."""
    exits = Counter(t for t, _ in records)
    deaths = Counter(t for t, dead in records if dead)
    last = max(exits)
    risk, p, series = len(records), Fraction(1), [Fraction(1)]
    for day in range(1, STOP + 1):
        if deaths[day]:
            p *= Fraction(risk - deaths[day], risk)
        risk -= exits[day]
        series.append(p)
    return series, last


def condition(sample, entry):
    """KM conditional on still being observed at the start of the entry day."""
    full, last = sample
    assert last >= entry and full[entry - 1] > 0
    return [full[d] / full[entry - 1] for d in GRID], last


def scenarios(series, last, denominator):
    """Two exact final areas after each day. The first adds all events next day."""
    accrued, answer = 0, []
    for s, d in zip(series, GRID, strict=True):
        z, remainder = divmod(denominator * s.numerator, s.denominator)
        assert not remainder
        if d < STOP:
            accrued += z
        late = accrued + max(0, STOP - d - 1) * z
        early = accrued if last > d else late
        answer.append((early, late))
    return answer


def year_tables(data, menu, year):
    samples = {}
    for sex in ("f", "m"):
        for site in CENTERS:
            common = full_sample(data[year, sex, site, "Control"])
            for g, entry in menu[year, sex].items():
                arm = full_sample(data[year, sex, site, g])
                samples[sex, site, g] = condition(arm, entry), condition(common, entry)
    denominator = 1
    for pair in samples.values():
        for curve, _ in pair:
            for s in curve:
                denominator = lcm(denominator, s.denominator)
    out = {}
    for key, (own, control) in samples.items():
        a = scenarios(*own, denominator)
        c = scenarios(*control, denominator)
        # For each control scenario, store upper and lower values for the arm's contrast.
        out[key] = [(hi - ce, lo - ce, hi - cl, lo - cl)
                    for (lo, hi), (ce, cl) in zip(a, c, strict=True)]
    return denominator, out


def aggregate(curves):
    return [tuple(map(sum, zip(*group))) for group in zip(*curves, strict=True)]


def two_leaders(values, column):
    """Two best distinct pairs (negative upper limit, name), respecting tie order."""
    a = b = None
    for g, x in values.items():
        item = (-x[column], g)
        if a is None or item < a:
            a, b = item, a
        elif b is None or item < b:
            b = item
    assert b is not None
    return a, b


def rank_day(values, shared=True):
    # The control extremizer is the same in every stratum because the ordering
    # of start ages is common. To exclude self, retain the runner-up as well.
    pairs = [(0, 1), (2, 3)] if shared else [(0, 3)]
    leaders = [(two_leaders(values, high), low) for high, low in pairs]
    ranking = []
    for arm, v in values.items():
        witnesses = []
        for (first, second), low in leaders:
            neg, name = first if first[1] != arm else second
            witnesses.append((neg + v[low], name))
        cost, challenger = min(witnesses)
        ranking.append((max(0, -cost), cost == 0 and challenger < arm, arm, challenger))
    return min(ranking)


def scan(block, scale, uncoupled):
    checked, relaxed, history = {}, None, []
    previous, previous_plain = None, None
    for i, d in enumerate(GRID):
        current = {g: path[i] for g, path in block.items()}
        value, lost, selected, witness = rank_day(current)
        assert previous is None or value <= previous
        previous = value
        if uncoupled:
            plain = rank_day(current, False)
            assert plain[0] >= value and (previous_plain is None or previous_plain >= plain[0])
            previous_plain = plain[0]
            if relaxed is None and plain[:2] == (0, False):
                relaxed = d
        history.append((value, lost, selected, witness))
        for budget in BUDGETS:
            ready = (value <= budget * scale) and (budget > 0 or not lost)
            if ready:
                checked.setdefault(budget, d)
                if budget == 0:
                    assert selected == history[checked[0] - START][2]
            else:
                assert budget not in checked
    assert len(checked) == len(BUDGETS)
    if uncoupled:
        assert relaxed is not None and relaxed >= checked[0]
    assert all(len(set(v[-1])) == 1 for v in block.values())
    return checked, history, relaxed


def enumerate_corner_cases():
    # Exact ties where one code or the other wins. A zero worst loss does not
    # imply the same name if the challenger wins a tie in one continuation.
    assert rank_day({"A": (1, 1, 1, 1), "B": (1, 1, 1, 1)})[:3] == (0, False, "A")
    assert rank_day({"A": (2, 0, 2, 0), "B": (2, 2, 2, 2)})[:3] == (0, True, "B")
    assert rank_day({"A": (2, 2, 2, 2), "B": (2, 0, 2, 0)})[:3] == (0, False, "A")
    # Terminal censoring, a tied event, and an event exactly on the entry day.
    s = full_sample([(500, 1), (600, 0), (730, 0), (730, 1)])
    curve, last = condition(s, 600)
    assert curve[0] == Fraction(1, 2) and scenarios(curve, last, 2)[0] == (365, 365)
    curve, last = condition(s, 730)
    assert curve[0] == Fraction(1, 2)
    curve, last = condition(full_sample([(730, 1), (1100, 0)]), 500)
    assert scenarios(curve, last, 2)[0] == (1, 365)
    assert scenarios(curve, last, 2)[-2:] == [(365, 365), (365, 365)]

    # Synthetic ambiguous positive-regret tie. Lexicographic order among
    # minimizers chooses B, whereas penalizing any possible lower-ranked
    # tie (even under a non-worst-case completion) would select C.
    assert rank_day({"A": (0, -1, 0, -1), "B": (2, 0, 2, 0), "C": (1, 1, 1, 1)})[:3] == (1, False, "B")

    # Exhaustively enumerate all future death/censor/continuation statuses
    # that affect the last three daily intervals. Both arms use the same
    # control row, but one arm's start excludes a known control death.
    day = STOP - 3
    choices = [(day + 1, 0), (day + 1, 1), (day + 2, 0), (day + 2, 1), (STOP, 0)]

    def area(known, completion, age):
        population = [(t, e) for t, e in [*known, completion] if t >= age]
        return sum(full_sample(population)[0][START:STOP])

    gaps = []
    for a, b, c in itertools.product(choices, repeat=3):
        first = area([], a, 365) - area([(600, 1)], c, 365)
        second = area([], b, 670) - area([(600, 1)], c, 670)
        gaps.append(first - second)
    assert max(gaps) == Fraction(365, 2) + 2
    assert min(gaps) == Fraction(363, 2) - 2
    # Scaled by two. With simultaneous extrema for the same control the
    # largest pairwise difference is 369/2. Separate extrema yield 371/2.
    assert 2 * max(gaps) == (2*365 - 365) - (2*363 - 2*365)
    assert 2 * max(gaps) < (2*365 - 363) - (2*363 - 2*365)


def run(folder):
    enumerate_corner_cases()
    data, menus = read_inputs(folder)
    reference = {}
    for row in table(HERE / "results" / "locks.csv"):
        key = (row["cohort"], row["sex"], row["holdout"], int(row["budget"]))
        assert key not in reference
        reference[key] = row
    checked, primary, inspected = 0, [], 0
    for year in sorted({y for y, s in menus}):
        if min(len(menus[year, sx]) for sx in ("m", "f")) < 2:
            continue
        factor, paths = year_tables(data, menus, year)
        for (sex, levels), holdout in itertools.product(
            [("m", "m"), ("f", "f"), ("both", "mf")], (*CENTERS, "none")
        ):
            groups = set.intersection(*(set(menus[year, sx]) for sx in levels))
            assert len(groups) >= 2
            for g in groups:
                assert len({menus[year, sx][g] for sx in levels}) == 1
            strata = [(sx, site) for sx in levels for site in CENTERS if site != holdout]
            material = {g: aggregate([paths[sx, site, g] for sx, site in strata]) for g in groups}
            final = min(groups, key=lambda g: (-material[g][-1][0], g))
            scale = factor * len(strata)
            main = len(levels) == 1 and holdout != "none"
            found, trace, relaxed = scan(material, scale, main)
            assert found[0] < STOP
            inspected += len(trace)
            for budget in BUDGETS:
                expected = reference.pop((year, sex, holdout, budget))
                day = found[budget]
                val, tie, pick, rival = trace[day - START]
                loss = material[final][-1][0] - material[pick][-1][0]
                assert 0 <= loss <= val <= budget * scale
                assert pick == expected["pick"] and final == expected["final"]
                assert (day, STOP - day, len(groups), int(day <= 900)) == tuple(
                    int(expected[k]) for k in ("day", "saved", "groups", "locked900"))
                assert float(expected["bound"]) == val / scale
                assert float(expected["bound900"]) == trace[900 - START][0] / scale
                assert float(expected["training_loss"]) == loss / scale
                if holdout != "none":
                    delta = sum(paths[sx, holdout, final][-1][0] - paths[sx, holdout, pick][-1][0]
                                for sx in levels)
                    assert float(expected["test_loss"]) == delta / (factor * len(levels))
                if main and budget == 0:
                    assert pick == final and not tie and int(expected["uncoupled_day"]) == relaxed
                    assert day > START
                    prev, tie0, p0, rival0 = trace[day - START - 1]
                    assert prev > 0 or tie0
                    primary.append(dict(year=year, sex=sex, held=holdout, day=day,
                                        days_saved=STOP-day, previous_minimax=prev / scale,
                                        previous_tie_lost=int(tie0), previous_pick=p0,
                                        previous_rival=rival0, locked_pick=pick,
                                        day_without_coupling=relaxed))
                checked += 1
    assert not reference and len(primary) == 96
    with (HERE / "thresholds.csv").open("w", encoding="utf8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(primary[0]))
        writer.writeheader()
        writer.writerows(primary)
    saved = [r["days_saved"] for r in primary]
    extras = [r["day_without_coupling"] - r["day"] for r in primary]
    print("Verified rows, daily decisions, primary thresholds:", checked, inspected, len(primary))
    print("Days saved (min, median, mean, max):", min(saved), median(saved), mean(saved), max(saved))
    print("Locked at 900, 1000:", sum(r["day"]<=900 for r in primary), sum(r["day"]<=1000 for r in primary))
    print("Previous tie-only obstructions:", sum(r["previous_tie_lost"] for r in primary))
    print("Coupling improvements (count, median, mean, max):",
          sum(d>0 for d in extras), median(extras), mean(extras), max(extras))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
