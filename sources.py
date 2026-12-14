"""Source-level calculations. Workbook values stay in memory."""

import csv
from collections import defaultdict
from decimal import Decimal
from io import BytesIO
from itertools import combinations, product
from xml.etree import ElementTree
from zipfile import ZipFile

import numpy as np
from openpyxl import load_workbook
from scipy import stats
from scipy.optimize import linear_sum_assignment

from support import ROOT, source

DIGESTS = {
    4: "3bca9eb9b41beaf7fdd36baa581305c1344742620af2bbdc2d1865248bdf3534",
    9: "20bf5cc546da5819efc61365aaf8c0481ebfe9afa6b7e6693e7b276bab82141e",
}
ARMS = ["C_ctrl", "C_depl", "U_ctrl", "U_depl"]


def book(folder, i):
    data = source(folder, f"41586_2019_1719_MOESM{i}_ESM.xlsx", DIGESTS[i])
    return load_workbook(BytesIO(data), data_only=True)


def check_field_precision(raw, rows):
    """Compare all decimal strings and binary64 values in the pinned Fig. 1J sheet."""
    with ZipFile(BytesIO(raw)) as archive:
        sheet = ElementTree.fromstring(archive.read("xl/worksheets/sheet4.xml"))
    values = {
        cell.attrib["r"]: cell.findtext("{*}v") for cell in sheet.findall(".//{*}c")
    }
    diffs = []
    for row in rows:
        if row["panel"] == "1J":
            x, y = values[row["cell"]], row["value"]
            if float(x) != float(y):
                raise ValueError("Figure 1J value differs after binary64 parsing")
            diffs.append(abs(Decimal(x) - Decimal(y)))
    if (len(diffs), sum(v != 0 for v in diffs), max(diffs)) != (
        116,
        78,
        Decimal("8e-16"),
    ):
        raise ValueError("Figure 1J decimal precision audit changed")
    print(
        "Fig. 1J: 116/116 equal in binary64, 78 XML decimal differences, maximum 8e-16 percentage points."
    )


def andresen(folder=None):
    with (ROOT / "data/andresen.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    if folder is not None:
        raw = source(
            folder,
            "203484.xlsx",
            "a32bfb6b5771763d22c61b4ce73a50ab7f9abb676768937535d161c299b444ee",
        )
        wb = load_workbook(BytesIO(raw), data_only=True)
        assert wb.sheetnames[3] == "Fig. 1J"
        check_field_precision(raw, rows)
        actual = []
        for panel, labels in [
            ("1D", ("U_depl", "U_ctrl")),
            ("1K", ("C_depl", "C_ctrl")),
            ("1J", ("C_pct", "U_pct")),
        ]:
            for j, series in enumerate(labels, 1):
                for col in list(wb["Fig. " + panel].columns)[j - 1][1:]:
                    if col.value is not None:
                        actual.append((panel, col.coordinate, series, col.value))
        assert actual == [
            (r["panel"], r["cell"], r["series"], float(r["value"])) for r in rows
        ]
    arms = defaultdict(list)
    for r in rows:
        arms[r["series"]].append(float(r["value"]))
    assert len(rows) == len({(r["panel"], r["cell"]) for r in rows}) == 167
    assert [len(arms[a]) for a in ARMS + ["C_pct", "U_pct"]] == [16, 7, 19, 9, 55, 61]
    return arms


def interaction(groups, relative):
    """Control-adjusted depletion contrast with Welch limits."""
    mu = np.array([np.mean(g) for g in groups])
    n = np.array([len(g) for g in groups])
    v = np.array([np.var(g, ddof=1) for g in groups]) / n
    if relative:
        v = v / mu**2
        mu = np.log(mu)
    df = v.sum() ** 2 / (v**2 / (n - 1)).sum()
    est = np.dot([-1, 1, 1, -1], mu)
    hw = stats.t.ppf(0.975, df) * np.sqrt(v.sum())
    values = np.array([est, est - hw, est + hw])
    return [round(float(x), 9) for x in (np.exp(values) if relative else values)]


def immune(groups):
    out = []
    for relative in [False, True]:
        omit = []
        for i, g in enumerate(groups):
            for j in range(len(g)):
                omit.append(
                    interaction(
                        [
                            v[:j] + v[j + 1 :] if k == i else v
                            for k, v in enumerate(groups)
                        ],
                        relative,
                    )
                )
        out.append(
            [
                "ratio" if relative else "additive",
                *interaction(groups, relative),
                sum(lo <= int(relative) <= hi for _, lo, hi in omit),
                len(omit),
            ]
        )
    return out


def net_kernel(paths, cap=None):
    """h(i,j) is net change for j minus net change for i, aligned at detection."""
    mat = np.zeros((len(paths), len(paths)), dtype=np.int64)
    for i, j in combinations(range(len(paths)), 2):
        a, b = paths[i], paths[j]
        stop = min(len(a), len(b))
        if cap is not None:
            stop = min(stop, cap)
        assert stop >= 1
        mat[i, j] = (b[stop - 1] - b[0]) - (a[stop - 1] - a[0])
    return mat - mat.T


def permutation(mat, keys):
    """Whole trajectories. Center on the mean over admissible assignments."""
    half = len(keys) // 2
    groups = defaultdict(list)
    for i, k in enumerate(keys):
        groups[k].append(i)
    options = [list(combinations(g, sum(i < half for i in g))) for g in groups.values()]
    assert np.array_equal(mat, -mat.T)
    # Terms within an assigned arm cancel by antisymmetry.
    totals = mat.sum(axis=1).tolist()
    obs = sum(totals[:half])
    vals = [
        sum(totals[i] for block in choice for i in block)
        for choice in product(*options)
    ]
    n = len(vals)
    total = sum(vals)
    extreme = sum(abs(v * n - total) >= abs(obs * n - total) for v in vals)
    return [obs, total, extreme, n]


def moments(a):
    return [len(a), int(sum(a)), int(sum(x * x for x in a))]


def duration_summary(paths, m):
    """Store group counts and sums, without individual rows or assignments."""
    c, s = np.split(np.array([len(p) - 1 for p in paths]), [m])
    elapsed = np.minimum.outer(c, s)
    shared = net_kernel(paths)[:m, m:]
    assert elapsed.min() == 3
    rows = []
    for k in range(3, int(elapsed.max()) + 1):
        mask = elapsed == k
        capped = net_kernel(paths, cap=k + 1)[:m, m:]
        rows.append(
            [
                k,
                int(mask.sum()),
                int(mask.any(axis=1).sum()),
                int(mask.any(axis=0).sum()),
                int(shared[mask].sum()),
                int(capped.sum()),
            ]
        )
    return rows


def kernel_summary(h):
    """Squared cell sum and range of totals removed by deleting a single animal."""
    return {
        "squares": int((h * h).sum()),
        "omitted_sums": [
            [int(t.min()), int(t.max())] for t in (h.sum(axis=1), h.sum(axis=0))
        ],
    }


def rebuild(folder):
    andresen(folder)
    w = book(folder, 4)
    b = w["Fig. 2b"]
    assert b["C4"].value == "MmuPV1/DMBA-UV" and b["M4"].value == "Sham/DMBA-UV"
    assert all(b.cell(i, 2).value == i for i in range(5, 26))
    values = np.array(
        [[b.cell(r, c).value for r in range(5, 26)] for c in range(3, 23)]
    )
    assert values.shape == (20, 21) and values.min() >= 0 and values.dtype.kind in "iu"
    starts = (values > 0).argmax(axis=1)
    paths = [v[s:] for s, v in zip(starts, values)]
    for j, (t, p) in enumerate(zip(starts, paths)):
        assert p[0] > 0 and w["Fig. 2a"].cell(j + 5, 2).value == t + 5
        assert w["Fig. 2a"].cell(j + 5, 3 + j // 10).value == 1
        assert w["Fig. 2c"].cell(j % 10 + 5, 2 + j // 10).value == p[-1]
    assert min(map(len, paths)) == 4
    endpoints = {}
    for label, a in [
        ("week25", values[:, -1]),
        ("onset_week", starts + 5),
        ("net_to_week25", [p[-1] - p[0] for p in paths]),
        ("four_visits", [p[3] - p[0] for p in paths]),
    ]:
        endpoints[label] = [moments(a[:10]), moments(a[10:])]
    matrix = net_kernel(paths)
    contrasts = []
    diagnostics = {}
    for label, mat in [
        ("shared", matrix),
        ("after_four", matrix - net_kernel(paths, 4)),
    ]:
        h = mat[:10, 10:]
        diagnostics[label] = kernel_summary(h)
        assignment = [
            int(h[linear_sum_assignment(h, maximize=m)].sum()) for m in [False, True]
        ]
        contrasts.append(
            [label, moments(h.sum(axis=1)), moments(h.sum(axis=0)), assignment]
        )
    tests = []
    for name, keys in [
        ("pooled", [0] * 20),
        ("week", starts),
        ("week_and_count", list(zip(starts, (p[0] for p in paths)))),
    ]:
        tests.append([name, *permutation(matrix, keys)])
    level = []
    for group in np.split(values, 2):
        entries = np.maximum(0, np.diff(group, axis=1, prepend=0)).sum()
        capacity = np.minimum(group[:, 1:], group[:, :-1]).sum()
        level.append([int(entries), int(capacity)])
    wb = book(folder, 9)
    xpc = []
    for panel, kind in [("5k", "any"), ("5l", "invasive")]:
        sheet = wb["Extended Data Fig. " + panel]
        assert (
            sheet["B3"].value
            == {
                "any": "Time to tumor (papilloma and cancer) onset (wk)",
                "invasive": "Time to cancer onset (wk)",
            }[kind]
        )
        assert [v.value for v in sheet["B4:D4"][0]] == [
            "Weeks post DMBA",
            "MmuPV1/DMBA-UV",
            "Sham/DMBA-UV",
        ]
        for t in [25, 30]:
            row = [kind, t]
            for col, rr in [("C", range(5, 20)), ("D", range(20, 33))]:
                data = [
                    (sheet["B" + str(i)].value, sheet[col + str(i)].value) for i in rr
                ]
                assert all(e in [0, 1] for d, e in data)
                row.extend(
                    [
                        sum(d <= t and e == 1 for d, e in data),
                        sum(d < t and e == 0 for d, e in data),
                        len(data),
                    ]
                )
            xpc.append(row)
    cd8 = wb["Extended Data Fig. 5i"]
    groups = [
        [cd8.cell(i, j).value for i in range(6, 16) if cd8.cell(i, j).value is not None]
        for j in range(2, 6)
    ]
    assert list(map(len, groups)) == [10, 10, 7, 7]
    return {
        "endpoints": endpoints,
        "contrasts": contrasts,
        "permutations": tests,
        "turnover": level,
        "xpc": xpc,
        "cd8_2019": immune(groups),
        "durations": duration_summary(paths, 10),
        "diagnostics": diagnostics,
    }
