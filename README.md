# Papillomavirus and skin cancer surveillance in mice

[![Verify analysis](https://github.com/tommac/papillomavirus-skin-cancer-surveillance/actions/workflows/verify.yml/badge.svg)](https://github.com/tommac/papillomavirus-skin-cancer-surveillance/actions/workflows/verify.yml)
[![Software DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25170277.svg)](https://doi.org/10.5281/zenodo.25170277)

How much of a difference in visible skin lesions remains when two mice have equal observation time after first detection? This software reanalyzes published counts from a selected, wart-free mouse cohort. It also checks evidence from separate experiments on immune cells and first invasive tumors.

![Contrasts in visible lesion counts, including a shared-duration difference of 4.07 lesions with an approximate 95 percent interval from 1.10 to 7.04](figures/lesions.svg)

In 20 mice, the average difference in net change was **4.07 lesions** over shared follow-up. By visit four, the longest fixed window available for every mouse, the difference was 1.40 (approximate 95% interval −0.16 to 2.96). The 100 comparisons reuse animals. Restricting label reassignments by first week and starting count changed the reference distribution substantially.

These data cannot identify individual lesion histories, biological initiation, immune mediation or protection in humans. Selection for wart-free status and conditioning on detection can bias comparisons. All analyses are exploratory.

## Revision analyses

The [entry bounds](results/entry_bounds.csv) allow equal entries after detection under either follow-up rule considered separately. The [joint analysis](results/joint_entries.csv) rules out equality under both rules for the same lesion history. If all mice contribute their entire post-detection follow-up and the two groups tie, the sham-minus-colonized entry difference over equal follow-up within pairs is at most −0.24 per pair. This follows from unequal observation weights. It does not identify which group actually had more entries.

Eight and ten elapsed weeks account for 71 of the 100 pairs and contribute 3.10 of the 4.07 lesions. The [duration breakdown](results/durations.csv) groups pairs by actual follow-up. The [truncation path](results/horizons.csv) instead retains all pairs and progressively extends the maximum follow-up. The estimate ranged from 3.56 to 4.62 after [omitting one animal](results/omit_one.csv). The [variance analysis](results/variance.csv) separates the interaction component in the projection estimate.

This checkout extends [the archived software](https://doi.org/10.5281/zenodo.25170277) at commit `d574781d2bf5c2f1846f49be51d29dcc8aee0dbb`. The [initial paper](https://certxiv.org/abs/certxiv:2612.00087v1) used the later verifier commit `37d71b56053adbeeb0db1a2f3d870e88e05afa95`. The DOI and CITATION.cff describe the archive. For the revision analyses, record the current commit separately with `git rev-parse HEAD`.

## Reproduce this checkout

Use Python 3.12 in the repository root. On Windows use the interpreter in .venv/Scripts.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m unittest discover -v
.venv/bin/python reproduce.py --check
```

The default run checks fourteen CSV files and two SVG figures from the included aggregate statistics and the attributed 2026 extract. Run without `--check` to write them. The workflow runs without network access after installation.

For **source-level reproduction**, obtain the three source workbooks under their respective terms using [DATA.md](DATA.md). The following command also reconstructs every entry in the aggregate input, including the whole-animal permutations, and checks the licensed extract against the original workbook.

```sh
.venv/bin/python reproduce.py --check --sources /path/to/source-directory
```

## Navigate

- [Methods, assumptions and output dictionary](METHODS.md)
- [Source links, attribution and data terms](DATA.md)
- [Estimates](results/estimates.csv) · [Reassignment tests](results/permutations.csv) · [Invasive endpoint bounds](results/xpc.csv)
- [Microscopy coverage](figures/coverage.svg) · [CD8 contrasts](results/depletion.csv)

The original animal measurements came from [Strickley et al. (2019)](https://doi.org/10.1038/s41586-019-1719-9) and [Andresen et al. (2026)](https://doi.org/10.1172/jci.insight.203484). Please cite those sources and the [archived software version](https://doi.org/10.5281/zenodo.25170277). See [CITATION.cff](CITATION.cff).

Original code is available under the [MIT license](LICENSE). Numerical material has separate terms. AI tools assisted with source review, software development, analysis, tests and documentation. This is research software, with no claim of clinical validation or external peer review.

## Offline journal check

Run `python -S -B verify.py` with Python 3.12 and its standard library. This checks the contrasts from aggregate moments, verifies the intervals by numerical integration and checks the label-reassignment arithmetic, turnover limits and microscopy counts. It also checks the duration, deletion and interaction calculations from summary inputs. Rebuilding the weekly trajectories and enumerating the label assignments requires the separate source-level run described above. The v1.0.0 archive contains the underlying analysis.

The same reproduction commands also check [post-detection entry bounds](results/entry_bounds.csv) separately. With the shared window, as few as 36 hypothetical replacements could equalize weighted entries. See [Methods](METHODS.md) for how comparisons reuse physical transitions across pairs. To check this calculation on its own run `python decompose.py` with optional `--sources /path/to/workbooks`.
