# Data sources and reuse

## What travels with this software

| File | Contents | Reuse |
|---|---|---|
| [andresen.csv](data/andresen.csv) | 167 nonblank entries from Figure 1 panels D, K and J, with panel, cell, analysis label and numeric value | © 2026 Andresen et al., [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| [summary.json](data/summary.json) | Newly computed group moments, contrasts, assignment totals, count bounds and diagnostic summaries | Original analysis contributions under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) to the extent rights subsist |
| results and figures | Aggregate calculations and original vector charts | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for original contributions |

© 2026 Tom Maciejewski for original contributions. The original documentation is also available under CC BY 4.0. The [MIT license](LICENSE) covers original software. The license of a source study is unaffected by this project. No endorsement by the investigators, journals or repositories is implied.

## Reconstruct from source workbooks

Use a directory outside the checkout. Save the files under the exact names below. Follow the source providers’ access and reuse terms. SHA-256 verification occurs before workbook parsing. A mismatch stops the run. The full digests and cell selections are in [sources.py](sources.py).

### Strickley et al., Nature (2019)

[Immunity to commensal papillomaviruses protects against skin cancer](https://doi.org/10.1038/s41586-019-1719-9). © 2019 The Author(s), under exclusive licence to Springer Nature Limited. [Article and legends](https://pmc.ncbi.nlm.nih.gov/articles/PMC6872936/). The workbooks and individual trajectories remain with the provider. The source check reads local copies in memory.

- [41586_2019_1719_MOESM4_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-019-1719-9/MediaObjects/41586_2019_1719_MOESM4_ESM.xlsx) contains Figure 2. Counts in 2b, cells C5–V25, are checked against first detection in 2a and the last count in 2c.
- [41586_2019_1719_MOESM9_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-019-1719-9/MediaObjects/41586_2019_1719_MOESM9_ESM.xlsx) contains Extended Data Figure 5. Panel i uses B6–E15 without blanks. Panels k and l use rows 5–32 for separate endpoints in XPC-deficient mice. No cross-panel identity is assumed.

### Andresen, Son, Joh and Demehri, JCI Insight (2026)

N. E. Andresen, H. G. Son, J. J. Joh and S. Demehri. [Virome antigens as triggers for immune recognition of mutant clones in normal tissues](https://doi.org/10.1172/jci.insight.203484). [Figure 1 workbook](https://insight.jci.org/articles/view/203484/sd/2) · [Direct workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203484/jci.insight.203484.sdval.xlsx) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Save as `203484.xlsx`.

We transposed the two columns of each panel into long format, omitted blanks, shortened group names and preserved sheet cell addresses. Percentages are shown to six decimal places. D and K give counts for the uninfected comparator (U) and colonized group (C). The control and depleted subgroups are labeled ctrl and depl. J records percentages. C_pct and U_pct refer to the respective columns. No animal IDs, cross-panel links or inferred groupings were added.

[The caption](https://pmc.ncbi.nlm.nih.gov/articles/PMC13313533/) specifies up to ten fields per mouse and six mice per group. The 61-entry column exceeds that capacity if one entry represents one field. Treat all allocations in the sensitivity analysis as hypothetical until the units and original animal mappings can be established.

### Source conventions for the revision

The Figure 2a–c legend specifies the wart-free comparison. Animal Studies reports randomization wherever possible and biocontainment for infected animals. The figure legend mentions two experimental sets. Individual allocation, cage and batch assignments are unavailable. UV Carcinogenesis defines discrete palpable lesions and reports one observer. In Figure 2b the two included arms start at C4 and M4. The additional colonized arm without the same exposure is excluded. In Extended Data Figure 5l, B3 identifies time to cancer, B4 gives the time unit, and C4 and D4 identify the arms. In the k and l sheets, F5 and F6 give the event and no-event codes 1 and 0. We treat a zero as right censoring. A zero before the chosen horizon leaves event status unknown. A zero at the horizon counts as event-free through that observation. These are analysis conventions. No reason for censoring is inferred.

The pinned Andresen workbook stores Figure 1J in sheet4.xml. For 78 of the 116 populated numeric cells the decimal string in the workbook represents a value differing from the corresponding CSV decimal by at most 8 × 10⁻¹⁶ percentage points. All 116 values match exactly after parsing as binary64, with no tolerance. The source check verifies cell addresses, labels, binary64 equality and the decimal discrepancy count and maximum. This comparison addresses numeric representation only. Fields cannot be assigned to animals from these columns.

The additional data/entry_bounds.json contains only sums of weighted increments and counts of replacement opportunities grouped by weight. Those summaries were computed from Figure 2b. They contain neither individual trajectories nor lesion identities. They follow the same terms as data/summary.json.
