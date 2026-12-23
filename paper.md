# When can a survival ranking no longer change?

**A retrospective analysis of the NIA Interventions Testing Program and a sharp bound for multi-arm decisions with a shared control**

22 December 2026 · AI-assisted research note · No human peer review · Priority unresolved

## Abstract

We distinguish predicting an outcome in another center from reproducing a ranking that will be computed in the same centers after more follow-up. In 16 historical mouse cohorts, each sex was evaluated separately by selecting one candidate using two centers and scoring it in the third. Moving a stratified logrank ranking from age 900 to 1095 days changed 20 of 96 selections. The mean change in held-out days alive between ages 730 and 1095, relative to contemporaneous controls, was **−0.62 days**. Descriptive year-block bootstrap quantiles were −2.56 and +1.20. This result does not establish equivalence.

Separately, for a ranking by the area between Kaplan–Meier curves over that age window, we derive the first age at which the final winner is forced for every admissible continuation of the observed records. Keeping the shared control internally consistent fixed the winner a median **56 age-days** before the horizon, 15 days earlier in paired median than a conservative calculation treating control futures as independent. No ranking was guaranteed by age 900. These guarantees concern the final reported statistic. They do not establish efficacy, predict a new center with certainty, measure healthspan, or justify stopping collection of safety or survival data.

## 1. Data and decision

We used a [fixed release of the QuantCell compilation](https://github.com/QuantCell/body-weight-geroprotector-efficacy/tree/97a655660de7aaf6a25e3f5e7e3802d20762fe19), which cites the [Mouse Phenome Database](https://phenome.jax.org/centers/ITP) and GeneNetwork. The original experiments belong to the [NIA Interventions Testing Program](https://www.nia.nih.gov/research/dab/interventions-testing-program-itp/). Cohort-specific articles are indexed in the source file named itp_experiment_references.csv. We analyzed the compiled records directly. This is one compilation, not two independent datasets.

All 36,973 rows matched across the survival CSV and the workbook in the same release, as multisets of cohort, center, sex, code, age and event. The workbook contained 36,973 distinct cohort–center–sex–ID combinations. There were 35,297 deaths and 1,676 removals. We used no body weights to rank candidates. The input menu was fixed using the release metadata and checked against actual group exposure by center.

The main analysis followed a local plan saved before computing group effects. The public copy expresses the original timestamp in UTC, with no other changes. Its SHA-256 is 7259b8dd4614fdc6e33b7940484a1f56c5f859edbb2a0a422fb95063d826035d. This retrospective plan has no external registration. We corrected eligibility for four sex-specific entries whose stated centers included control-only sites. We did not combine differently timed arms. Ten rows differed between the metadata site field and raw treatment presence.

| Cohort | Issue | Treatment in this analysis |
|---|---|---|
| 2013 | Two sex-specific rows lacked the weight used in the source model | Excluded by the planned metadata filter, restored in sensitivity checks |
| 2018 | Six rows listed two centers, although the survival data included all three | Excluded by the planned metadata filter, restored in the raw-availability analysis |
| 2020 | Four rows listed all centers, although the two distinct starts were observed at different sites | Excluded from cross-center ranking. The [original article, Table 1](https://doi.org/10.1007/s11357-024-01176-2) explains the difference |

The source site field describes a weight analysis. Presence of a control arm can suffice for a site to be listed even if the named candidate was absent. The primary inclusion flag also depends on model availability. The sensitivity check that drops both derived filters is particularly important because the filters could use information from the third center.

The main comparison retained 170 sex-specific candidate groups and 33,911 distinct animal records including shared controls, with 32,700 deaths. There were 32 cohort-by-sex choices and three possible held-out centers per choice. Centers were TJL, UM and UT. Cohort years covered 2004–2007, 2009–2017 and 2019–2021. The same candidate code need not indicate the same intervention schedule in different years. The exercise tests transfer within a cohort. It does not replicate a particular schedule in a future cohort.

## 2. Primary comparison

For each candidate, age at entry was the first listed starting month multiplied by 365.25/12, rounded to the nearest day. Within a cohort, sex and center we retained treated and control records followed to at least that age. Comparisons are conditional on availability then. This conditioning may affect comparability. We also used all records and a common age of 42 days as alternatives. The analysis unit for uncertainty summaries is the cohort year. We did not have cage identifiers for a randomization-based analysis.

For each training center, at each event age up to the cutoff, let $m,n$ be treated and control counts at risk and $a,b$ the corresponding deaths. Withdrawals tied with deaths remain at risk for the calculation. Add

$$
 U=\frac{mb-na}{m+n},\qquad
 V=\frac{mn(a+b)(m+n-a-b)}{(m+n)^2(m+n-1)}
$$

when $m+n>1$. The score is the sum of $U$ across ages and training centers divided by the square root of the sum of $V$, or zero at zero variance. Higher is better. We use the score for ranking only. Ties are resolved by code. In the primary comparison neither cutoff had any ties for first place.

The evaluation outcome in the held-out center is the treated-minus-control difference in area under the Kaplan–Meier survival curves from age 730 to 1095 days, abbreviated WMST here. Curves start at the candidate-specific entry age and retain the survival probability accumulated before age 730. Areas are in days alive in that window per record at risk at entry. An unrestricted expected lifespan and a causal estimate of the rate of aging would require different information. No main-analysis curve required extrapolation beyond a last withdrawal with positive estimated survival.

The two training cutoffs are 900 and 1095. The primary contrast is the held-out WMST for the late winner minus that for the early winner. We first average over sexes and centers within each year, then give years equal weights. Six observations in a year share data. The 96 folds are not independent experiments. We resampled 16 whole years with replacement 20,000 times, seed 20261222. The resulting percentile range is descriptive. Cohort menus may depend on earlier findings. For instance, an [interim signal from 2018 influenced the 2019 program](https://doi.org/10.1007/s11357-023-01011-0) and did not persist in the completed analysis.

| Training rule | Mean held-out WMST gain, days | Above the uniform menu mean, days | Folds ahead of uniform mean |
|---|---:|---:|---:|
| Uniform choice, analytic expectation | 18.13 | 0.00 | — |
| Logrank at 730 | 39.03 | 20.89 | 70/96 |
| Logrank at 900 | 49.12 | 30.99 | 83/96 |
| Logrank at 1095 | 48.50 | 30.37 | 77/96 |
| Difference in survival probability at 900 | 49.66 | 31.53 | 82/96 |
| Mean WMST through 900 | 44.73 | 26.59 | 79/96 |
| Mean WMST through 1095 | 47.83 | 29.70 | 79/96 |
| Smaller of the two center WMST gains through 1095 | 45.35 | 27.22 | 75/96 |
| Choosing after seeing the evaluation data, unattainable benchmark | 59.06 | 40.93 | — |

The age-900 and age-1095 logrank winners agreed in 76 folds. Waiting improved held-out gain by more than 20 days in three folds and reduced it by more than 20 in five. The largest improvement was 24.47 days and the largest deterioration was 42.69. Twenty days is a descriptive threshold chosen after the primary result. The 730-day rule had a larger average deficit against 1095 of 9.48 days, with year-resampling quantiles 3.80 and 15.18. No rule was tuned and validated on separate programs. The largest mean in this table is not an estimate of the value of an optimized policy.

## 3. Two sources of uncertainty

Removing each whole year in turn put the primary mean in the range −1.02 to −0.16 days. Mean late-minus-early differences were −0.96 days in 2004–2014 and −0.06 in 2015–2021, +0.70 for males and −1.93 for females, and −0.45, −1.95 and +0.55 for TJL, UM and UT respectively. These descriptive splits have little independent replication.

| Sensitivity analysis | Folds | Same winner | Late minus early, days | Year-bootstrap quantiles |
|---|---:|---:|---:|---:|
| Main | 96 | 76 | −0.62 | [−2.56, 1.20] |
| Evaluate through 1000 | 96 | 76 | −1.23 | [−2.96, 0.33] |
| All records | 96 | 76 | −0.42 | [−3.31, 2.26] |
| Common entry at 42 days | 96 | 76 | −0.42 | [−3.31, 2.26] |
| Entry by 12 months | 90 | 70 | −0.32 | [−2.94, 2.17] |
| Entry by 9 months | 78 | 59 | −0.66 | [−3.64, 2.16] |
| Restore 2013 weight exclusions | 96 | 76 | −0.62 | [−2.56, 1.20] |
| Raw three-center availability only | 102 | 80 | −1.20 | [−3.38, 0.81] |

The common day-42, nine-month and metadata checks were added after the plan. A separate exploratory analysis required a single winner for both sexes and used only common arms, with four strata for training. Now the mean difference was **+1.54 days**, with 39/48 identical choices. One comparison contributed a 91.16-day difference. A useful ranking depends on the decision being made. Pooling the sexes changes both the score and the eligible menu.

There is another uncertainty beyond sampling variation. Keeping the actual choices and the sets at entry fixed, replace a removed animal's unknown total lifetime in the window by any value between time already lived in it and the full 365 days. This changes the target to the actual mean in a finite group. Aggregate each animal's signed coefficient across all comparisons first. Shared controls can cancel. Assign the lower endpoint to positive coefficients and the upper endpoint to negative ones for the minimum, and reverse for the maximum. This gives **[−2.90, +1.79] days** for the overall late-minus-early contrast. The endpoints are sharp under this completion model. They are not bootstrap limits and do not allow the rankings to be recomputed after learning previously missing outcomes.

## 4. An exact stability question

This exploratory section uses the WMST ranking, not logrank. We retain all actual deaths and permanent withdrawals through the close of integer day $t$, $730\le t\le H=1095$. All entries have occurred. Each subject still under observation may have any subsequent event or removal date from $t+1$ onward, including survival beyond $H$. No enrolled subject can be added later. With an empty risk set, carry the last Kaplan–Meier value forward. These are assumptions about the set of possible completed records.

**Question.** Could any admissible continuation change the final leader by mean WMST gain? If a gap of up to $\epsilon$ days is allowed, can we already choose a candidate whose final measured disadvantage cannot exceed $\epsilon$?

The use of extreme future survival curves goes back to [Betensky (2015)](https://doi.org/10.1177/1740774515586176). [Rufibach et al., Section 6.1](https://doi.org/10.1002/pst.2300) explicitly discuss opposing extreme curves for an RMST difference. We focus on the dependence created by a shared control when normalizations differ and on the earliest certified choice among multiple alternatives. We have not established priority for this formulation.

### A sharp pairwise bound

In one stratum let $D_i$ be the area difference accrued from day 730 to $t$ for candidate $i$. Let $u_i$ be its treatment survival at $t$ and $v_i$ the corresponding control survival. The controls for different candidates are drawn from the same records, conditioning on survival and observation at their different entry ages. By $t$ their remaining risk set and all subsequent Kaplan–Meier multipliers are common. The control levels $v_i$ need not agree.

Write $r=H-t$, $l=\min(1,r)$. A nonempty risk set has a remaining normalized area between $l$ and $r$. The endpoints are attained by events for all remaining subjects on the next day or by no events through $H$. For an empty risk set use $r$ for both endpoints. Denote the lower endpoint for treatment $i$ by $l_i$ and that for the common control by $l_c$.

With distinct treatment groups and no further restrictions on continuations, the **maximum final advantage of $j$ over $i$**, for $j\ne i$, is exactly

$$
 B_{ji}=D_j-D_i+r u_j-l_i u_i
       +\max\{l_c(v_i-v_j),r(v_i-v_j)\}.
$$

Indeed the two treatment arms can take opposite extremes independently. The control term is a single unknown future integral times $v_i-v_j$. Choose its maximizing endpoint once for the shared control. This simultaneously attains all terms for this pair. If normalization is identical, the entire control term vanishes. Taking two independent worst cases for that control can overstate the threat to the leader.

Average this bound over disjoint training strata with the same weights as the ranking. The average is sharp since each stratum can separately realize its own extreme. The worst regret of choosing $i$ is $\max(0,\max_{j\ne i}\bar B_{ji})$. A rival attaining the largest bound suffices, so different rivals do not have to realize their extremes together. A budget $\epsilon>0$ is feasible exactly when the smallest of these regrets is at most $\epsilon$. With zero tolerance and alphabetical tie breaking, require every rival's advantage to be nonpositive and strictly negative for any rival earlier in the tie order.

The set of continuations shrinks with $t$, so readiness is monotone and the first qualifying day can be found by bisection. A direct implementation compares all pairs. When the order of entry ages is consistent across strata, the order of the $v_i$ is consistent too. Therefore only two global control scenarios are needed, taking the lower endpoint in every stratum or the upper endpoint in every stratum. In each scenario, keep the two largest upper scores with their codes. For each candidate compare its lower score with the largest rival upper score, excluding itself. This takes linear time in the number of candidates per stratum after computing the curve summaries. Our independent implementation scans all days using this reduction and exact integers.

### Retrospective lead time

| Allowed loss in the final training score | Median days ahead of 1095 | Mean days ahead | Ready by age 1000 | Different final choice |
|---|---:|---:|---:|---:|
| 0 | 56 | 61.42 | 18/96 | 0/96 |
| 5 | 69.5 | 75.00 | 27/96 | 2/96 |
| 10 | 83 | 86.27 | 35/96 | 4/96 |
| 20 | 102 | 104.89 | 61/96 | 7/96 |

The exact-choice lead ranged from 2 to 163 days. Compared with separate worst cases for the same control, coupling its future advanced the certificate in 95/96 comparisons, with paired median 15 days and maximum 38. None was ready at age 900 even at a 20-day tolerance. In a separate analysis with all three centers used to rank and no held-out evaluation, the zero-tolerance median lead was 58.5 days for separate sexes and 72 days for a common choice.

This is lead time in **age**, conditional on a fixed menu and a specified reported statistic. Different birth dates, delayed entry of records, discrepancies in the definition of a withdrawal, and future audit corrections can all affect calendar-time use. Earlier knowledge of the eventual rank might support scheduling a review. Stopping observation would remove information needed to evaluate other outcomes and would change the completed data.

## 5. What can be checked next

The cross-center estimates compare fixed historical decisions. The mathematical guarantee concerns a different task, same-data stability. A prospective test would freeze the candidate menu without using any future eligibility field, archive blinded choices and readiness dates, continue outcome collection, and evaluate predeclared timing and error criteria on new cohorts. The most important missing evidence is how age-based lead time translates to actual calendar time and to better choices in an independent program.

This archive contains survival and withdrawal times. It cannot measure time free of disability, tell whether biological aging slowed, or determine human benefit. The provisional contribution is a testable way to separate early prediction, statistical uncertainty and deterministic stability.

## 6. Reproduction

The source repository contains [input data and citations](https://github.com/QuantCell/body-weight-geroprotector-efficacy/tree/97a655660de7aaf6a25e3f5e7e3802d20762fe19/data/inputs), the [experiment table](https://github.com/QuantCell/body-weight-geroprotector-efficacy/blob/97a655660de7aaf6a25e3f5e7e3802d20762fe19/data/outputs/experiment_table.csv) and [data terms](https://github.com/QuantCell/body-weight-geroprotector-efficacy/blob/97a655660de7aaf6a25e3f5e7e3802d20762fe19/DATA_LICENSE.md). No animal-level data are redistributed. The accompanying downloader copies four pinned public files after checking their SHA-256 digests. The analyses do not execute external code.

Use Python 3.10+ in the directory containing this note. The primary comparison, timing certificates and unit tests require only the standard library. The workbook audit uses openpyxl. The separate replication uses NumPy for resampling.

~~~sh
python -B fetch_inputs.py itp
python -B test_screen.py
python -B test_lock.py
python -B screen.py itp
python -B extra.py itp
python -B lock.py itp
python -B reproduce.py
python -B audit_inputs.py itp
python -B lock_audit.py itp
~~~

The primary code and an independent rational implementation agreed on all 96 pairs of selections, with maximum absolute discrepancy in contrasts below $1.5\times10^{-13}$ days. Independent bootstrap draws give slightly different quantiles. The timing certificates were checked against a separate daily scan over 366 dates for 192 menus, covering all 768 menu-by-tolerance results. Independent implementations and reviews were produced by AI agents. There has been no external peer review.


**Public research record.** Research initiated and coordinated by Vladislav Kashcheev; derivations, code, analyses and independent automated checks were produced by AI agents (Anthropic Claude and OpenAI Codex/Astra). No human peer review or independent human verification is claimed. This is a provisional discussion preprint, not a peer-reviewed publication or established priority.

[Original public note and source](https://gist.github.com/vkascheev/95e4dd15661d46834e437a5a3bc5374b).
