# MC-CFA

A collaboration between Katoo van de Ven and Ana Oprițescu.

**A Monte Carlo study of measurement-invariance tests for ordinal multigroup CFA.** It compares the χ² difference test with the permutation test (`semTools::permuteMeasEq`), with Likert items treated either as ordinal or as continuous. The population values come from a 4-factor CFA fitted to Fisher Temperament Inventory (FTI) data, with right-handed respondents compared against left-handed and ambidextrous respondents.

Written in R with **lavaan**, **semTools** and **MASS**.

---

## Study design

The simulation follows the ADEMP structure (Aims, Data-generating mechanism, Estimand, Methods, Performance measures; Morris et al., 2019).

| | |
|---|---|
| **Aim** | Find out whether the χ² difference test and the permutation test detect loading (metric) non-invariance across two groups, and whether treating 4-point items as ordinal or as continuous changes that. |
| **Data generation** | 2 groups (right = reference, left + ambidextrous = focal), 4 correlated factors × 5 four-category items. Loadings, factor correlations and thresholds come from the real FTI fit (see below). Latent responses are generated under the delta parameterization and cut at the thresholds. |
| **Conditions** | 3 levels of non-invariance (none / small / large) × 2 levels of group-size balance (balanced / unbalanced) = **6 conditions** |
| **Estimand** | Whether loadings are equal across groups. This is known from the simulation: equal under *none*, unequal under *small* and *large*. |
| **Methods** | 4 analyses run on every simulated data set (a paired design): χ² difference test (ordinal), χ² difference test (continuous), permutation test (ordinal), permutation test (continuous) |
| **Performance** | Rejection rate at α = .05, which is the Type I error rate under *none* and power under *small*/*large*. Also failure counts and Monte Carlo standard errors (MCSE). |

### Population model

The script first fits the full 56-item, 4-factor ordinal CFA (14 items per FTI scale) to the real data, with the two handedness groups. Within each scale it keeps the **5 items with the highest loadings in the right-handed group** and saves their loadings, factor covariances and thresholds to `pop_values.rds`.

| Factor (FTI scale) | Selected items |
|---|---|
| F1 Curious/Energetic | Q1, Q2, Q7, Q8, Q10 |
| F2 Cautious/Social norm compliant | Q17, Q19, Q21, Q25, Q27 |
| F3 Analytical/Tough-minded | Q29, Q30, Q32, Q34, Q42 |
| F4 Prosocial/Empathetic | Q44, Q46, Q50, Q52, Q56 |

The selected loadings range from about .58 to .81. The full 56-item model takes several minutes per fit, which is too slow to use inside a simulation, so the simulation uses this reduced 20-item model.

### Conditions

- **Non-invariance**: the loading of the first selected item of each factor (Q1, Q17, Q29, Q44) is lowered in the focal (left) group by **0.05** (*small*) or **0.20** (*large*). The *small* size was calibrated with a pilot run of 100 χ²-only replications.
- **Group sizes**: these come from the cleaned FTI data, with the 22 respondents missing handedness removed (N = 4,945).
  - *unbalanced*: 4,292 right-handed vs 653 left-handed or ambidextrous (the real ≈ 87/13 split)
  - *balanced*: the same total split equally between the groups (2,472 each)

### Methods compared

| Analysis | Items treated as | Baseline model → constrained model | Test |
|---|---|---|---|
| `chisq_ordinal` | ordinal (WLSMV) | equal thresholds → + equal loadings (Wu & Estabrook, 2016) | scaled χ² difference (`lavTestLRT`) |
| `chisq_continuous` | continuous (ML) | configural → equal loadings | χ² difference (`lavTestLRT`) |
| `perm_ordinal` | ordinal | same as `chisq_ordinal` | permutation test, 200 permutations (`permuteMeasEq`) |
| `perm_continuous` | continuous | same as `chisq_continuous` | permutation test, 200 permutations (`permuteMeasEq`) |

The χ² tests use **1,000 replications** per condition. The permutation tests are far more expensive, so they run on **replications 1–200 only**. Those are the same data sets as the first 200 χ² replications, so the comparison is paired.

---

## Results

All 14,400 analyses converged, and no data set had an empty response category.

Each cell shows the rejection rate at α = .05 with its MCSE in brackets. For the *none* rows the MCSE is computed at the nominal rate of .05.

| Truth | Groups | χ² ordinal | χ² continuous | Perm. ordinal | Perm. continuous |
|---|---|---|---|---|---|
| none (Type I error) | balanced | .051 (.007) | .029 (.005) | .030 (.012) | .035 (.013) |
| none (Type I error) | unbalanced | .051 (.007) | .028 (.005) | .060 (.017) | .050 (.015) |
| small (power) | balanced | .400 (.015) | .408 (.016) | .450 (.035) | .515 (.035) |
| small (power) | unbalanced | .179 (.012) | .152 (.011) | .195 (.028) | .220 (.029) |
| large (power) | balanced | 1.000 | 1.000 | 1.000 | 1.000 |
| large (power) | unbalanced | 1.000 | 1.000 | 1.000 | 1.000 |
| *replications* | | *1,000* | *1,000* | *200* | *200* |

**Main findings**

- **Type I error.** The ordinal χ² difference test held the nominal level (.051 in both conditions). The continuous (ML) χ² test was conservative (≈ .03, about 3 MCSEs below .05). Both permutation tests stayed within 2 MCSEs of .05.
- **Small non-invariance is hard to detect.** A loading difference of .05 on 4 of 20 items was detected about 40–52% of the time with balanced groups. With the realistic 87/13 split, detection fell to about 15–22%. Group balance mattered more than which test was used.
- **Permutation vs χ².** On the same 200 data sets, the permutation tests rejected somewhat more often in the *small* conditions. For example, with continuous items and balanced groups the rates were .515 (permutation) vs .420 (χ²), and with unbalanced groups .220 vs .150. With only 200 replications, these estimates carry MCSEs of about .03.
- **Large non-invariance** was detected in every replication by every method.
- **Cost.** One ordinal permutation test took about **16 minutes**. By comparison, an ordinal χ² test took ~12 s, a continuous permutation test ~47 s and a continuous χ² test under 0.5 s. The full run used about 350 worker-hours, roughly 32 hours of wall-clock time on 11 cores. Ran on a Ryzen 5 9600x with 16gb of 5600Mhz RAM.


---

## Repository structure

```
MC-CFA/
├── MC_CFA.R              # the whole pipeline: item selection on real data + simulation + performance
├── data2.csv             # FTI data as read by the script (semicolon-separated)
├── FTI-data/
│   ├── data.csv          # original Open Psychometrics release (tab-separated)
│   └── codebook.txt      # item wording and variable coding
├── pop_values.rds        # population values (20 selected items); regenerated by the script
├── results_raw.rds       # all raw results: one row per condition × replication × analysis
├── results_v2_nrep1000_nperm200_np200_fast1_scale1.00/
│   └── cond{1-6}_chunk{001-046}.rds   # per-chunk results (resume points)
└── sessionInfo.txt       # R and package versions used
```

`results_raw.rds` is a data frame with the columns `cond_id`, `balance`, `truth`, `rep`, `method`, `p`, `status` and `secs`.

---

## Reproducing the study

**Requirements:** R (tested with 4.6.1) and the packages `lavaan`, `semTools` and `MASS` (`parallel` ships with R).

```r
install.packages(c("lavaan", "semTools", "MASS"))
setwd("path/to/MC-CFA")   # the script uses paths relative to the repository root
source("MC_CFA.R")
#Plots packages
install.packages("ggplot2") 
install.packages(c("flextable", "officer"))
```

The script runs in this order:

1. It reads `data2.csv`, fits the 56-item model and writes `pop_values.rds`.
2. It runs the simulation in parallel, writing one `.rds` file per chunk of replications.
3. It combines the chunks into `results_raw.rds` and prints the performance table, the failure reasons and the session info.

**Things to know before running**

- **Resuming:** chunks that already exist in the results folder are skipped. With the shipped folder in place, a rerun therefore only re-aggregates the existing results. The folder name encodes the settings, so changing `NREP`, `NPERM`, `NREP_PERM`, `PERM_FAST` or `SIZE_SCALE` automatically starts a new folder.
- **Worker count:** the shipped chunks were written with `N_CORES = 11` (`CHUNK = 22` replications per file). On a machine with a different core count, the chunk boundaries shift. Before resuming into the shipped folder, set `N_CORES <- 11`, or run in a fresh folder.
- **Quick code check:** set `NREP <- 4`, `NREP_PERM <- 2`, `NPERM <- 10` first.
- **Skipping the permutation tests:** `RUN_PERM <- FALSE` runs the χ² tests only, which takes hours rather than days.
- **Defining functions only:** define `SKIP_RUN <- TRUE` before calling `source()`. The script then defines all functions and settings but skips the simulation run and the performance summary. The real-data fit at the top still runs.
- **Generator check:** `check_generator()` simulates n = 20,000 from the population values and reports how far the recovered loadings and thresholds are from the true values.

---

## Data

The data are the **Fisher Temperament Inventory** responses (N = 4,967, collected in 2019) published by [Open Psychometrics](https://openpsychometrics.org/_rawdata/) as `FTI-data.zip`. The FTI has 56 four-point Likert items covering four temperament scales (Brown, Acevedo & Fisher, 2013). See `FTI-data/codebook.txt` for item wording and all other variables.

`data2.csv` is a semicolon-separated re-save of `FTI-data/data.csv`. The script uses only two parts of it: the item responses (`Q1A`–`Q56A`) and `hand`. Both are identical to the original. During conversion, the free-text `major` column was split across extra columns, which shifts every column after it. For any other variable, use `FTI-data/data.csv`.

---

## Software

Results were produced with R 4.6.1 (Windows 11), lavaan 0.7-3, semTools 0.5-10 and MASS 7.3-66. See `sessionInfo.txt` for the full listing.

---

## References

- Brown, L. L., Acevedo, B., & Fisher, H. E. (2013). Neural correlates of four broad temperament dimensions: Testing predictions for a novel construct of personality. *PLoS ONE, 8*(11), e78734.
- Jorgensen, T. D., Kite, B. A., Chen, P.-Y., & Short, S. D. (2018). Permutation randomization methods for testing measurement equivalence and detecting differential item functioning in multigroup confirmatory factor analysis. *Psychological Methods, 23*(4), 708–728.
- Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine, 38*(11), 2074–2102.
- Wu, H., & Estabrook, R. (2016). Identification of confirmatory factor analysis models of different levels of invariance for ordered categorical outcomes. *Psychometrika, 81*(4), 1014–1045.
