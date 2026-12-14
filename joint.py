"""Feasible contrasts for the same replacement events under two time windows."""

import json
from itertools import accumulate
from pathlib import Path

from support import table


def conditioned_bounds(gap, weighted_gap, colonized, sham):
    """Extrema of weighted sham minus colonized entries given unweighted equality.

    Each weight represents one available replacement. For fixed numbers of
    replacements, the smallest and largest sums are attained by sorting.
    """

    def partials(weights):
        return [
            list(accumulate(sorted(weights, reverse=rev), initial=0))
            for rev in (False, True)
        ]

    cl, ch = partials(colonized)
    sl, sh = partials(sham)
    extrema = [
        (weighted_gap + sl[s] - ch[s + gap], weighted_gap + sh[s] - cl[s + gap])
        for s in range(len(sl))
        if 0 <= s + gap < len(cl)
    ]
    if not extrema:
        raise ValueError("Unweighted equality is infeasible")
    return min(x for x, _ in extrema), max(y for _, y in extrema)


def joint_outputs(data):
    groups = json.loads((Path(__file__).parent / "data/entry_bounds.json").read_text())
    arms = ["colonized", "sham"]
    full = groups["shared"]
    base = full["sham"]["entries"] - full["colonized"]["entries"]
    weights, first = [], []
    for i, arm in enumerate(arms):
        values = [w for w, n in full[arm]["slots"] for _ in range(n)]
        # Also cover replacements never used by a pair if such slots exist.
        missing = data["turnover"][i][1] - len(values)
        if missing < 0:
            raise ValueError("Shared slots exceed whole follow-up capacity")
        weights.append(values + [0] * missing)
        ep = data["endpoints"]
        first.append(ep["week25"][i][1] - ep["net_to_week25"][i][1])
    assert len(weights[0]) == 197 and len(weights[1]) == 522
    assert min(min(w) for w in weights) > 0
    assert first == [13, 17]
    rows = []
    for label, subtract in [
        ("including_detection", [0, 0]),
        ("after_detection", first),
    ]:
        c, s = [v[0] - x for v, x in zip(data["turnover"], subtract, strict=True)]
        lo, hi = conditioned_bounds(s - c, base, *weights)
        rows.append([label, c, s, s - c, lo, hi, lo / 100, hi / 100])
    return table(
        "start colonized_min sham_min extra_colonized_to_tie "
        "weighted_min weighted_max mean_min mean_max",
        rows,
    )
