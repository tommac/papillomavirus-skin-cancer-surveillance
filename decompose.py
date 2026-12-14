"""Sharp bounds on visible entries using one set of latent transitions per animal."""

import argparse
import csv
import itertools
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def aggregate_pair_weights(paths, others, cap):
    # Each real transition contributes to w comparisons. Aggregate unknown
    # one-for-one substitutions by the number of times they are counted.
    base_entries = base_losses = 0
    capacities = Counter()
    for path in paths:
        for t, (a, b) in enumerate(itertools.pairwise(path), 1):
            if t > cap:
                break
            w = sum(len(other) > t for other in others)
            if w == 0:
                break
            base_entries += w * max(0, b - a)
            base_losses += w * max(0, a - b)
            capacities[w] += min(a, b)
    return {
        "entries": base_entries,
        "losses": base_losses,
        "slots": [[w, n] for w, n in sorted(capacities.items()) if n > 0],
    }


def aggregate(colonized, sham):
    return {
        label: {
            "colonized": aggregate_pair_weights(colonized, sham, k),
            "sham": aggregate_pair_weights(sham, colonized, k),
        }
        for label, k in [
            ("week3", 3),
            ("shared", min(max(map(len, colonized)), max(map(len, sham))) - 1),
        ]
    }


def rebuild(folder):
    from sources import book

    tab = book(folder, 4)["Fig. 2b"]
    paths = []
    for col in range(3, 23):
        counts = [tab.cell(row, col).value for row in range(5, 26)]
        assert all(type(x) is int and x >= 0 for x in counts)
        first = next(i for i, x in enumerate(counts) if x)
        paths.append(counts[first:])
    return aggregate(paths[:10], paths[10:])


def dp(slots):
    # Integer knapsack. Cost is the number of physical replacement events.
    best = {0: 0}
    for w, count in slots:
        for _ in range(count):
            for x, k in sorted(best.items(), reverse=True):
                best[x + w] = min(best.get(x + w, k + 1), k + 1)
    return best


def bounds(data):
    c, s = (data[key] for key in ("colonized", "sham"))
    a = s["entries"] - c["entries"]
    loss = s["losses"] - c["losses"]
    C, S = dp(c["slots"]), dp(s["slots"])
    # Equal weighted entries need a + extra_sham == extra_colonized.
    ties = [(k + C[a + x], x) for x, k in S.items() if a + x in C]
    cost, sham = min(ties) if ties else (None, None)
    return [a, loss, a - loss, max(C), max(S), a - max(C), a + max(S), cost, sham]


def check(sources=None, write=False):
    p = ROOT / "data/entry_bounds.json"
    data = json.loads(p.read_text())
    if sources and data != rebuild(sources):
        raise ValueError("Weighted inputs differ")
    results = [[k, *bounds(v)] for k, v in data.items()]
    path = ROOT / "results/entry_bounds.csv"
    columns = [
        "window",
        "entries_gap",
        "losses_gap",
        "net_gap",
        "capacity_colonized",
        "capacity_sham",
        "min_gap",
        "max_gap",
        "min_replacements_to_tie",
        "extra_sham_weight_at_min",
    ]
    if write:
        with path.open("w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([columns, *results])
    with path.open() as f:
        if list(csv.reader(f)) != [columns] + [
            [str(x) if x is not None else "" for x in row] for row in results
        ]:
            raise ValueError("Weighted outcome mismatch")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path)
    args = parser.parse_args()
    check(args.sources)
    print("Post-detection bounds verified.")
