"""Rebuild aggregate outputs with no internet connection."""

import numpy as np
from scipy.stats import t

from charts import count_plot, interval_plot
from field_limits import sensitivity
from joint import joint_outputs
from sources import ARMS, andresen, immune, rebuild
from support import main, table


def estimate(a, b, paired=False):
    sizes = np.array([a[0], b[0]])
    sums = np.array([a[1], b[1]])
    ss = np.array([a[2], b[2]])
    means = sums / sizes
    parts = (ss - sums**2 / sizes) / (sizes - 1) / sizes
    if paired:
        # Row and column totals summarize the same shared-duration contrast.
        assert sums[0] == sums[1]
        parts = parts / sizes[::-1] ** 2
        diff = sums[0] / sizes.prod()
    else:
        diff = means[1] - means[0]
    df = parts.sum() ** 2 / np.sum(parts**2 / (sizes - 1))
    half = t.ppf(0.975, df) * np.sqrt(parts.sum())
    return diff, diff - half, diff + half


def bounds(c, cm, nc, s, sm, ns):
    assert 0 <= c <= c + cm <= nc and 0 <= s <= s + sm <= ns
    return s / ns - (c + cm) / nc, (s + sm) / ns - c / nc


def kernel_variance(rows, cols, squares):
    """Crossed-kernel ANOVA using cell squares and marginal totals."""
    m, total, row_ss = rows
    n, col_total, col_ss = cols
    assert m > 1 and n > 1 and total == col_total
    # Scale by m*n so the integer cancellation is exact.
    numer = m * n * squares - m * row_ss - n * col_ss + total**2
    assert numer >= 0
    residual_ss = numer / (m * n)
    ms = residual_ss / ((m - 1) * (n - 1))
    row_part = (m * row_ss - total**2) / ((m - 1) * (m * n) ** 2)
    col_part = (n * col_ss - total**2) / ((n - 1) * (m * n) ** 2)
    projection = row_part + col_part
    correction = ms / (m * n)
    return [
        squares,
        residual_ss,
        ms,
        row_part,
        col_part,
        projection,
        correction,
        projection - correction,
    ]


def diagnostics(d):
    sections, caps, omissions, variances = [], [], [], []
    name, rows, cols, _ = d["contrasts"][0]
    assert name == "shared"
    pairs = rows[0] * cols[0]
    available = pairs
    previous = 0
    for k, count, colonized, sham, total, capped in d["durations"]:
        if count:
            sections.append(
                [k, count, colonized, sham, total, total / count, total / pairs]
            )
        caps.append([k, available, capped / pairs, (capped - previous) / pairs])
        previous = capped
        available -= count
    assert available == 0 and previous == sum(r[4] for r in sections) == rows[1]
    for name, a, b, _ in d["contrasts"]:
        info = d["diagnostics"][name]
        variances.append([name, *kernel_variance(a, b, info["squares"])])
        spans = []
        for arm, (low, high), m in zip(
            ("colonized", "sham"), info["omitted_sums"], (a[0], b[0]), strict=True
        ):
            n = pairs - pairs // m
            span = [(a[1] - high) / n, (a[1] - low) / n]
            omissions.append([name, arm, m, *span])
            spans.append(span)
        omissions.append(
            [
                name,
                "either",
                a[0] + b[0],
                min(x[0] for x in spans),
                max(x[1] for x in spans),
            ]
        )
    return {
        "results/durations.csv": table(
            "elapsed_weeks pairs distinct_colonized distinct_sham sum mean contribution",
            sections,
        ),
        "results/horizons.csv": table(
            "cap_weeks pairs_reaching_cap capped_mean increment", caps
        ),
        "results/omit_one.csv": table(
            "contrast omitted_arm deletions minimum maximum", omissions
        ),
        "results/variance.csv": table(
            "contrast sum_squares residual_ss residual_ms row_part column_part projection subtraction corrected",
            variances,
        ),
    }


def analyze(d):
    out = diagnostics(d)
    out["results/joint_entries.csv"] = joint_outputs(d)
    endpoints = {k: estimate(*d["endpoints"][k]) for k in sorted(d["endpoints"])}
    for k, a, b, span in d["contrasts"]:
        endpoints[k] = estimate(a, b, True)
    out["results/estimates.csv"] = table(
        "contrast sham_minus_colonized lower95 upper95",
        [[k, *z] for k, z in endpoints.items()],
    )
    out["results/pairings.csv"] = table(
        "contrast min_complete_pairing max_complete_pairing",
        [[k, lo / a[0], hi / a[0]] for k, a, b, (lo, hi) in d["contrasts"]],
    )
    out["results/permutations.csv"] = table(
        "preserved observed reference_mean extreme total two_sided",
        [[k, v / 100, s / n / 100, x, n, x / n] for k, v, s, x, n in d["permutations"]],
    )
    out["results/xpc.csv"] = table(
        "outcome week min_gap max_gap", [[k, w, *bounds(*a)] for k, w, *a in d["xpc"]]
    )
    (a, b), (c, f) = d["turnover"]
    out["results/turnover.csv"] = table(
        "extra_sham replacements_to_tie share_of_capacity feasible",
        [[i, c - a + i, (c - a + i) / b, int(c - a + i <= b)] for i in range(f + 1)],
    )
    g = andresen()
    recent = immune([g[key] for key in ARMS])
    out["results/depletion.csv"] = table(
        "year scale estimate lower95 upper95 omissions_covering_null total_omissions",
        [
            [yr, *r]
            for yr, rows in [(2019, d["cd8_2019"]), (2026, recent)]
            for r in rows
        ],
    )
    fields = [("Colonized", g["C_pct"]), ("Uninfected", g["U_pct"])]
    out["results/microscopy.csv"] = table(
        "column entries mean_percent reported_capacity excess",
        [[k, len(v), np.mean(v), 60, max(0, len(v) - 60)] for k, v in fields],
    )
    out["figures/lesions.svg"] = interval_plot(
        [
            (label, *endpoints[k])
            for k, label in [
                ("week25", "Final count at week 25"),
                ("four_visits", "Change by visit four"),
                ("shared", "Equal follow-up per pair"),
                ("net_to_week25", "Change to week 25"),
            ]
        ]
    )
    out["figures/coverage.svg"] = count_plot(
        "Microscopy coverage",
        "Reported maximum of 60 fields in each group",
        [(k, len(v)) for k, v in fields],
        65,
        60,
        "Entries in Figure 1J  /  No animal-level inference",
    )
    out["results/hypothetical_fields.csv"] = table(
        "assumed_cap lower_difference upper_difference", sensitivity(g)
    )
    return out


if __name__ == "__main__":
    main(rebuild, analyze)
