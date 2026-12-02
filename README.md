# Three modes of ADC target variation in urothelial carcinoma

Code, derived results and manuscript for an analysis of how antibody–drug
conjugate (ADC) target expression varies with TP53/RB1 progression and with the
neuroendocrine-like phenotype in urothelial carcinoma.

**Finding.** Of 46 ADC targets, 21 vary along a validated TP53/RB1 expression
axis, 5 vary along a neuroendocrine phenotype axis and also step at the
transition, and 9 step only. NECTIN-4, TROP-2 and SEZ6 — the targets of
enfortumab vedotin, sacituzumab govitecan and ABBV-706 — are in the third group:
their expression is set by luminal differentiation and switches at the
neuroendocrine-like phenotype, and cannot be anticipated from progression state
or from TP53/RB1 genotype.

## Layout

| Path | Contents |
|---|---|
| `manuscript/` | manuscript in Markdown |
| `code/` | the analysis pipeline, one numbered script per step |
| `code/ref/` | gene sets, consensus-classifier centroids, the locked 50-gene axis |
| `results/` | every derived number the manuscript cites, as JSON and CSV |
| `figures/` | manuscript figures |

Raw expression and mutation data are **not** in this repository. They are public:
TCGA-BLCA (2017) and IMvigor210 via cBioPortal, UROMOL from its published
supplement, GSE240057 (PARCB) from GEO. `code/00_download_data.py` fetches them.

## Reproducing

```bash
export NEBC_DATA=/path/to/data          # where 00_download_data.py put the cohorts
export NEBC_OUT=results                 # where derived outputs go
export NEBC_SIG=code/ref/axis_clean_50g.json
python3 code/01_classify.py             # then 02, 03b, and 25 onward
bash code/run_all.sh 1 2                # or run a range
```

`code/verify_manuscript.py` re-checks reported numbers against `results/`.
Note that it was written against the earlier version of this analysis; see
`code/REBUILD_CLEAN.md` for what changed and why.

## What was rebuilt, and why

An earlier version of this analysis contained three nested circularity errors,
all found, verified in code and corrected. `code/REBUILD_CLEAN.md` documents
each one. In short:

1. **Gene selection used the endpoint.** The axis was selected and ranked using
   the log2 fold change in the six neuroendocrine-like tumours, which were also
   the analysis endpoint. The current axis is ranked on the genotype contrast
   alone; only 8 of 50 genes overlap with the earlier list.
2. **Basal and luminal were a single difference term.** A `basal − luminal`
   covariate constrains both to one coefficient and cannot absorb luminal
   variance. They are now separate covariates everywhere.
3. **The classifier centroids contained the measured antigens.** The published
   consensus-MIBC centroids include 13 of the 46 panel genes, among them
   NECTIN4, TACSTD2, SEZ6 and NCAM1, so class assignment partly depended on the
   endpoints. Centroids were rebuilt from the remaining 844 genes; the
   neuroendocrine-like labels were unchanged, and every contrast here uses the
   endpoint-free version.

## Cohorts and statistical power

| Cohort | n | TP53/RB1 co-altered | Genotype called from | Detectable at 80% power |
|---|---|---|---|---|
| TCGA-BLCA | 398 | 67 | mutation + deep deletion | 0.38 SD |
| IMvigor210 | 341 | 25 | mutation only (panel) | 0.58 SD |
| UROMOL (NMIBC) | 371 | 12 | mutation only | 0.82 SD |
| UTUC | 32 | 1 | mutation only | not informative |

The genotype null rests on TCGA alone. UROMOL points the other way for NECTIN-4
(−0.65, 95% CI −1.16 to −0.14) and is reported as an unresolved stage
discrepancy, not set aside. UTUC was excluded as uninformative.

## Licence and citation

Analysis code: MIT. Manuscript text: all rights reserved pending publication.
