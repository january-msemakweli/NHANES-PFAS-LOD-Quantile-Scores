# Detection Limits and Quantile Scores for Serum Per- and Polyfluoroalkyl Substances and Body Mass Index in the National Health and Nutrition Examination Survey

Analysis code for the NHANES PFAS quantile-score study.

This analysis asks whether qgcomp-style quantile scores stay identified when
serum PFAS values fall below the limit of detection (LOD), and whether a
collapsed score changes an illustrative BMI contrast.

## Paper map

| Paper item | Script | Output |
| --- | --- | --- |
| Methods: share rule, `q = 4` | `lean/quantile_collapse.lean` | Lean check |
| Table 1A and Figure 1A | `R/03_table1a_identification.R` | `output/table1a_identification.csv` |
| Table 1B and Figure 1B | `R/04_table1b_bmi.R` | `output/table1b_bmi.csv` |
| Figure 1 | `R/05_figure1.R` | `output/figure1_identification_bmi.tif` |

## Analysis choices

- Cycles, kept separate: 2015-2016 (`PFAS_I`), 2017-2018 (`PFAS_J`), August 2021-August 2023 (`PFAS_L`)
- Primary panel: total PFOA, total PFOS, PFHxS, PFNA
- Secondary panel: PFDeA, PFUA, Me-PFOSA-AcOH
- Quantile scores use unweighted type-7 cuts and `q = 4`
- Under inverse empirical CDF cuts, a score is unidentified when the
  below-LOD share reaches or exceeds `1/q = 0.25`
- Under type-7 cuts, the filled score loses levels only after that share
  passes `1/q` by a margin that depends on n. On these files the type-7
  bin counts matched the `1/q` rule
- BMI model: adults 20 years and older, survey weights, adjusted for age and sex
- Three score arms: collapsed CDC fill, rank tie-break, truncated MICE
- Rank and MICE seed: `20261219`
- Full-range contrast: per-unit coefficient times mixture levels minus 1
- Full-range intervals: per-unit intervals times mixture levels minus 1

Race, education, and poverty enter the MICE predictors. The BMI model does
not adjust for them. The three arms are therefore not comparable on
confounder content.

## Reproduce the analysis

R 4.5.3 was used, with haven 2.5.5, survey 4.5, mitools 2.4, mice 3.19.0,
qgcomp 2.18.10, ggplot2, patchwork, and ragg. Lean 4.37.1 checks the share
rule. Lean is optional for rebuilding Table 1 and Figure 1.

From the repository root:

```r
install.packages(c(
  "haven", "survey", "mitools", "mice", "qgcomp",
  "survival", "ggplot2", "patchwork", "ragg"
))
```

```bash
Rscript run_all.R
```

`run_all.R` downloads the CDC files if needed, rebuilds Table 1 and
Figure 1, and runs Lean when `lean` is on PATH.

Each script can also be run alone after the CDC files are in `data/raw/`.

## Data

See `data/README.md` for CDC URLs and SHA-256 hashes. The XPT files are
public and are not stored in git.

## Citation

If you use the code, cite this archive:

Msemakweli JG. Detection Limits and Quantile Scores for Serum
Per- and Polyfluoroalkyl Substances and Body Mass Index in the
National Health and Nutrition Examination Survey: analysis code.
Zenodo. 2026. <https://doi.org/10.5281/zenodo.25465574>

## License

MIT. See `LICENSE`.
