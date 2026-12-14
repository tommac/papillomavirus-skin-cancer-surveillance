# Statistical methods and output guide

## What the software estimates

The primary descriptive cohort contains 10 sham and 10 colonized, wart-free mice. Each contributes 21 weekly counts (weeks 5 through 25). Start at each mouse’s first positive count. For each colonized mouse i and sham mouse j, let L be the smaller number of available visits including detection. Use zero-based visit indices.

```text
H(i,j) = [sham(j,L−1) − sham(j,0)] − [colonized(i,L−1) − colonized(i,0)]
```

[estimates.csv](results/estimates.csv) includes the mean of H, the final count, change through week 25, detection week, change to visit four and the additional shared-duration change after visit four. Only the detection-week contrast uses weeks. The rest use counts. A positive contrast means a higher value in sham mice. The observations cannot distinguish biological disappearance from changes in detectability.

- Fixed endpoints use independent-group Welch intervals. The shared contrasts use an approximate projection variance, the sample variance of row means divided by 10 plus that of column means divided by 10. Degrees of freedom use the Welch–Satterthwaite approximation. This can count a small residual component twice. The independent units are animals. Cage and experimental batch identifiers were unavailable.
- [pairings.csv](results/pairings.csv) gives the minimum and maximum means among all complete one-to-one pairings via linear assignment. These indicate sensitivity to pairing, without quantifying sampling uncertainty.
- [permutations.csv](results/permutations.csv) compares all whole-animal allocations under three rules. Preserve group sizes, then additionally first week, then first week and count jointly. For each rule count distances at least as large as the observed distance from its own reference mean. Antisymmetry cancels comparisons within each allocated arm. Restricting exchanges can shift the reference mean. No assignment mechanism was verified. Initial lesions can be affected by exposure and restricting on them can introduce bias.
- [turnover.csv](results/turnover.csv) uses the positive adjacent increments as minimum visible entries. The smaller count at adjacent visits is the maximum number of hidden one-for-one replacements. Equalizing entries requires 56 more replacements in the colonized group. Rows above its capacity are flagged infeasible. Events wholly between visits are outside this accounting.

## Separate endpoints

[xpc.csv](results/xpc.csv) bounds the difference in observed-cohort proportions. A zero at the horizon counts as known event-free through it. Earlier censoring gives an unknown outcome. Assign unknowns to opposite extremes. Death could make some completions impossible. The bounds omit population uncertainty. The any-tumor and invasive panels do not establish progression within a lesion.

[depletion.csv](results/depletion.csv) uses the additional depleted-minus-control difference in colonized mice, and the ratio of depleted-to-control mean ratios. The ratio intervals use a log-scale delta approximation. The omission columns count single-animal deletions whose interval includes the null. The two studies have different stopping weeks and comparator contexts.

![Fifty-five and sixty-one microscopy entries against a reported capacity of sixty](figures/coverage.svg)

[microscopy.csv](results/microscopy.csv) describes entries only. For [hypothetical_fields.csv](results/hypothetical_fields.csv), assume six animals per arm with 1–11 or 1–12 fields apiece. Enumerate feasible integer group sizes. For fixed sizes, assigning small values to the largest inverse-size weights minimizes the equal-animal average. Reverse for its maximum, then subtract opposite endpoints across arms. The sensitivity limits are in percentage points, colonized minus uninfected. The cap of 10 cannot accommodate 61 observations. No allocation is identified by the data.

## Aggregate schema

In summary.json, endpoints have triples of sample size, sum and sum of squares, colonized then sham. Contrasts have the same triples for row and column totals, then optimal assignment sums. Permutations store the observed cross-group sum, sum over all allocations, extreme count and total. Divide cross-group sums by 100 for a mean. Turnover holds minimum and replacement capacity by arm. XPC stores events, unresolved cases and denominator by arm. CD8 entries hold scale, estimate, interval and omission diagnostics.

The default replay uses the stored moments and enumeration summaries. The source-level run additionally derives those inputs from the journal workbooks. No pooled effect or multiplicity-adjusted confirmatory result is claimed.

## Shared duration and sensitivity analyses

For the observed cohort, the 100-pair mean is descriptive. The model underlying the intervals imagines repeated independent draws of animals within each arm, with independent arms and the same selection and observation rules. Fixed-window targets are differences of marginal means of those endpoints. The shared-duration target is the expectation of H for independent draws of one animal from each selected population. Selection, unknown housing and experimental clustering may compromise these assumptions.

- [durations.csv](results/durations.csv) partitions the 100 cells by elapsed duration d = L − 1. It counts distinct animals within each stratum. An animal can contribute in several strata. The contribution is the sum in that stratum divided by 100. Only nonempty strata appear.
- [horizons.csv](results/horizons.csv) compares net changes through min(k, d) for each pair. Shorter pairs retain their last comparison in the 100-pair denominator. The first increment spans detection through week three. Thereafter the increment is the change since the previous cap. Only pairs with d ≥ k can contribute to this change. The sequence has overlapping observations and cannot date a biological effect.
- [omit_one.csv](results/omit_one.csv) deletes one whole row or column at a time and divides the remaining sum by 90. Each stratum gives a range of the ten estimates, with an overall range across all 20 deletions. These are sensitivity ranges.

In summary.json each durations row gives k, the number of pairs with d = k, the numbers of distinct colonized and sham mice in those pairs, the sum of their contrasts and the sum across **all** pairs at cap k. The diagnostics entries give the sum of squared cell contrasts and the extrema of the row and column totals, respectively.

## Crossed-kernel variance

Write m and n for the row and column counts, T for the sum of the contrasts, Q for their sum of squares and R and C for the sums of squared row totals and squared column totals. The doubly centered sum of squares and its mean square are

```text
SS = Q − R/n − C/m + T²/(mn)
MS = SS / [(m−1)(n−1)]
```

Under the sampling assumptions above, decompose each kernel into its mean, centered conditional means given the row and column animal, and a residual with zero conditional mean given either animal. Different residual cells are uncorrelated even when they share one animal. Denote the three component variances by A, B and W. Then the grand mean has variance A/m + B/n + W/(mn). The row and column projection terms have expectations A/m + W/(mn) and B/n + W/(mn). Double centering removes both main effects. Since the residual covariance matrix is W times the identity and the centering projection has rank (m−1)(n−1), MS estimates W without bias.

[variance.csv](results/variance.csv) subtracts MS/(mn) from the projection variance. The archived intervals in estimates.csv retain their original approximation. The subtraction is a variance diagnostic and makes no claim of exact interval coverage. Removing the net change at visit four subtracts an additive matrix, giving identical residuals in the two rows. The nonadditive unit test enumerates all independent draws with replacement of two and three animals from two small synthetic populations and checks the variance identity against the exact sampling variance.

## Entries over the same post-detection windows

The [new analysis](decompose.py) counts entries and exits after the first positive visit. The calendar-time analysis in turnover.csv counts the initial lesions too. No original trajectories are distributed. For each transition after detection, its weight is the number of mice from the other group still observed for that long. An optional common cap of three elapsed weeks retains the same 100 pairs. In data/entry_bounds.json, entries and losses are weighted positive and negative increments. Each slot [w, n] means that n one-for-one replacements are feasible at weight w. The same assignment of replacements is used for every pair involving a mouse.

In [entry_bounds.csv](results/entry_bounds.csv) all numerical columns except min_replacements_to_tie are totals over pairs. Divide by 100 for the mean. The minimum entry contrast allocates every feasible replacement to the colonized group and none to sham. Reverse to get the maximum. A bounded integer calculation retains the minimum number of physical replacements for each feasible weighted total per arm. It minimizes the sum of costs over all solutions giving equal weighted entries. The limiting costs have simple witnesses. For the shared window, 35 replacements counted ten times and one counted twice add 352 in the colonized group. For the three-week cap, 12 counted ten times add 120. Any one change has weight at most ten. These are hypothetical counts of replacement events between observations. Nothing identifies the true turnover rate.

## One replacement history under two follow-up rules

[Joint entry bounds](results/joint_entries.csv) address whether the same history can make both the unweighted full-follow-up entry gap and the weighted gap zero. Start with 106 sham and 50 colonized minimum entries including detection. Subtracting the initial counts of 17 and 13 gives 89 and 37 after detection. The 522 sham and 197 colonized slots are the same either way. Every slot has positive shared weight in these data.

For an unweighted tie, physical replacements in colonized mice must exceed those in sham mice by the corresponding gap g. Enumerate sham replacements s from zero to the smaller of 522 and 197−g. For each s the lowest weighted gap is 352 plus the s smallest sham weights minus the s+g largest colonized weights. Reverse the order for the upper bound. These endpoints are attainable by retaining the corresponding number of lesions independently at each transition. No assumption of a continuous range between integer endpoints is needed.

Equivalently, a replacement with weight w has deficit 10−w. The total available deficit is 144 in colonized mice. At equality after detection the weighted gap cannot exceed 352−520+144 = −24 over 100 pairs. This upper bound is attained by selecting every colonized slot below weight ten plus 16 slots of weight ten, with no sham replacements. The conditional bounds express constraints on histories using the same counts. Neither equality assumption is observed.
