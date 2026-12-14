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
