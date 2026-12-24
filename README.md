# Reproducible Bayesian Network Meta-Analysis Code & Datasets (ASJ 2026)

**Manuscript:** *Efficacy, Safety, and Outcome Perception of Assisted Liposuction Technologies: A Systematic Review and Bayesian Network Meta-Analysis*  
**PROSPERO Registration:** CRD420251144871

## Software Environment
- **R:** v4.3.3
- **Packages:** `gemtc` (v1.1.2), `coda`, `rjags`, `metafor`, `igraph`
- **MCMC Backend:** JAGS v4.3.2
- **Reproducibility Seed:** `set.seed(2026)` (4 independent MCMC chains; 20,000 burn-in/adaptation iterations; 50,000 sampling iterations; thinning = 10; 20,000 posterior draws)

## Directory Structure
- `inputs/` — 12 verified arm-level input CSV datasets (`SPWI`, `AER`, `TOT`, `NAH`, `SHDI`, `STECR`, `PE`, `PS`, `SRR`, `Pain24h`, `Pain7_14d`, `GC`).
- `run_pure_nma_asj.R` — **Stage 1:** Fits primary Bayesian random-effects NMA models across all connected continuous and binary outcomes (and direct pairwise contrast for `SHDI`).
- `fix_gc_convergence.R` — **Stage 2:** Fits the contrast-based log-OR Global Complications (`GC`) primary NMA (11 informative studies, 30 convergent arms, `n = 89,998` evaluated study arms/treated sites; `89,951` unique patients) and the CosmetAssure-exclusion sensitivity NMA (`GC_excl_Saad2025`, 9 studies, `n = 19,902`) using weakly informative half-normal heterogeneity priors `dhnorm(0,1)` (max PSRF = 1.002).
- `run_gc_inconsistency.R` — **Stage 3:** Evaluates global and local network consistency for `GC` via Unrelated Mean Effects (UME; Consistency DIC = 35.87 vs. UME DIC = 36.22, ΔDIC = +0.35) and Bayesian node-splitting (`LAL+SAL vs. PAL`, P = .272; `LAL+SAL vs. UAL+SAL`, P = .679).
- `nma_results/master_model_fit.csv` — Validated model-fit, heterogeneity (`τ`, `τ²`), and Gelman–Rubin convergence (`max PSRF ≤ 1.005`) summary table matching Supplemental Table 1.

## Execution Order
Run all scripts from inside `reproducible_code/` using portable relative paths (`./inputs` → `./nma_results`):

```bash
Rscript run_pure_nma_asj.R
Rscript fix_gc_convergence.R
Rscript run_gc_inconsistency.R
```

## Methodological & Data-Mapping Notes
1. **Cala Uribe et al. (2024) Endpoint Mapping:** `PS.csv` (`n = 630`, 7 arms including `SAL n = 8` and `UAL+SAL n = 20`) and `GC.csv` (`n = 678`, 8 arms including `PAL n = 8`) reflect the distinct subgroupings reported for each endpoint in the primary publication; `Figure 6` plots all 16 arm-level nodes across endpoints (`90,772` node entries across `90,479` unique analyzed patients).
2. **SMD Formulation:** `standardize_to_smd()` computes unadjusted pooled-SD standardized mean differences (`Cohen's d`).
3. **Sparse-Cell Exclusion (`n < 5`):** Applied strictly to binary `GC` MCMC estimation (`fix_gc_convergence.R`); continuous `PS` retains all arms (`n = 4` in `UAL_RFAL_Plasma_PAL`).
4. **Split-Body Studies:** Arm-level modeling without within-patient correlation imputation provides conservative variance estimates.
5. **NAH Terminology Equivalence:** The labels *"Normalized Aspirate Blood Loss (NAH)"* (Figure 10 plot title; Supplemental Tables 7A, 7C, and 7D) and *"Normalized Aspirate Hemoglobin (NAH)"* (Methods, Table 1, Supplemental Table 5D, and Figure 10 legend) refer to the exact same standardized outcome (mL of whole blood per 1,000 mL of pure supernatant fat).
6. **Targeted Continuous Endpoint Maximum (`n = 845` Unique Patients):** The upper bound of `845` unique patients reported in the Results corresponds to `TOT` combining connected cohorts (`269` unique patients, accounting for split-body duplication in Prado et al., 2006) and disconnected direct contrasts (Ibrahiem, 2022 `n = 119` + Kluska et al., 2024 `457` unique patients across `465` treated zones). In `PS`, the total comprises `846` evaluated study arms/sites across `826` unique patients (Nagy & Vanek, 2012 `20` unique / `40` sites + Ibrahiem, 2022 `176` + Cala Uribe et al., 2024 `630`).
7. **GRADE Table S7 SAL Baseline & Plasma Monotherapy Scope:** The `2.86%` Baseline SAL rate for `GC` in Supplemental Table 7 (`1,617 / 56,555`) is computed directly across all SAL arms of the 24 `GC` studies in Supplemental Table 4 (aligned with the Table S7 subtitle); restricting strictly to the 11 informative non-double-zero studies yields a crude rate of `1,617 / 56,284 = 2.87%`. In Table S7F, the primary adjunctive protocol evaluated against SAL is `Plasma + SAL`, whereas the isolated `Plasma` monotherapy arm (Ruff et al., 2022, `0/21`) is reported in full in Figure 18, Supplemental Table 5K, and Supplemental Table 6.
