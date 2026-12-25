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
1. **Cala Uribe et al. (2024) Endpoint Mapping:** `PS.csv` (`n = 630`, 7 arms including `SAL n = 8` and `UAL+SAL n = 20`) and `GC.csv` (`n = 678`, 8 arms including `PAL n = 8`) reflect the distinct subgroupings reported for each endpoint in the primary publication; `Figure 6` plots all 16 arm-level nodes across endpoints (`90,772` node entries across `90,493` unique analyzed patients within the `98,435` cohort records).
2. **SMD Formulation:** `standardize_to_smd()` computes unadjusted pooled-SD standardized mean differences (`Cohen's d`).
3. **Sparse-Cell Exclusion (`n < 5`):** Applied strictly to binary `GC` MCMC estimation (`fix_gc_convergence.R`); continuous `PS` retains all arms (`n = 4` in `UAL_RFAL_Plasma_PAL`).
4. **Split-Body Studies:** Arm-level modeling without within-patient correlation imputation provides conservative variance estimates.
5. **NAH Terminology Equivalence:** The labels *"Normalized Aspirate Blood Loss (NAH)"* (Figure 10 plot title; Supplemental Tables 7A, 7C, and 7D) and *"Normalized Aspirate Hemoglobin (NAH)"* (Methods, Table 1, Supplemental Table 5D, and Figure 10 legend) refer to the exact same standardized outcome (mL of whole blood per 1,000 mL of pure supernatant fat).
6. **Targeted Continuous Endpoint Maximum (`n = 845` Unique Patients):** The upper bound of `845` unique patients reported in the Results corresponds to `TOT` combining connected cohorts (`269` unique patients, accounting for split-body duplication in Prado et al., 2006) and disconnected direct contrasts (Ibrahiem, 2022 `n = 119` + Kluska et al., 2024 `457` unique patients across `465` treated zones). In `PS`, the total comprises `846` evaluated study arms/sites across `826` unique patients (Nagy & Vanek, 2012 `20` unique / `40` sites + Ibrahiem, 2022 `176` + Cala Uribe et al., 2024 `630`).
7. **GRADE Table S7 SAL Baseline & Plasma Monotherapy Scope:** The `2.86%` Baseline SAL rate for `GC` in Supplemental Table 7 (`1,617 / 56,555`) is computed directly across all SAL arms of the 24 `GC` studies in Supplemental Table 4 (aligned with the Table S7 subtitle); restricting strictly to the 11 informative non-double-zero studies yields a crude rate of `1,617 / 56,284 = 2.87%`. In Table S7F, the primary adjunctive protocol evaluated against SAL is `Plasma + SAL`, whereas the isolated `Plasma` monotherapy arm (Ruff et al., 2022, `0/21`) is reported in full in Figure 18, Supplemental Table 5K, and Supplemental Table 6.
8. **Primary-Source Extraction & Adjudication Provenance:** All arm-level inputs in Supplemental Table 4 and `inputs/*.csv` were audited against the 26 primary PDFs under the following pre-specified extraction and adjudication rules:
   - **Pre-Specified 6-Event Major Safety Composite (`GC`: Seroma, Hematoma, Necrosis, Thermal Burn, DVT/PE, Contour Irregularity/Fibrosis):**
     - *Triana et al. (2009):* Historical dry SAL (`n = 7,933`) excluded per tumescent-era eligibility; `SAL 1,367/16,874` sums Table 2 composite events (`Seroma 1,012 + Fibrosis 337 + Skin necrosis 8 + DVT 5 + PE 5`), excluding infection (`2`), anemia (`13`), and mortality (`3`), while `UAL+SAL (158/307)` and `LAL+SAL (212/1,145)` match Table 2 totals excluding universal pain; `SRR (337/16,874; 6/307; 23/1,145)` reflects the stated `2%` tumescent-era revision rate (p. 511).
     - *Saad et al. (2025):* `GC` counts (`247/39,216`, `2/279`, `14/5,181`, `147/21,903`, `16/2,845`) sum Table 3 `Hematoma + PE + DVT` (the CosmetAssure categories mapped to the 6-event surgical/thromboembolic composite).
     - *Ruff et al. (2024):* `GC` counts (`8/50` UAL+SAL; `15/100` UAL+Plasma+SAL) sum Table 8 `Seroma + Hematoma` (`7 + 1` and `13 + 2`).
     - *Kluska et al. (2024):* `GC` counts (`14/229` Plasma+SAL; `30/236` RFAL+SAL) represent the adjudicated thermal/fluid/contour subset of procedure-related adverse events from Table 6.
     - *Ruff et al. (2022):* `GC` (`13/171` UAL+Plasma+SAL vs. `0/21` Plasma monotherapy) reflects the primary seroma-adjudicated comparison against the non-aspirated helium plasma arm.
     - *Ibrahiem (2022):* `GC` (`10/53`, `4/66`, `8/57`) is adjudicated from Table 5 surgical complications; `PE` and `PS` are reconstructed from Table 4 4-point ordinal distributions.
     - *Regidor et al. (2001):* `GC` (`8/30` UAL+SAL vs. `0/55` SAL) conservatively assigns the 5 confirmed UAL entry-site burns plus 3 disturbing asymmetries requiring touch-up to the UAL arm (p. 155).
     - *Transient/Expected Sequelae Adjudication:* Self-limiting transient neuropraxia, paresthesia/hyperalgesia, localized erythema, ecchymosis, and mild edema are excluded from major `GC` in *Igra & Satur (1997)* (`1/27` thermal erosion retained; 1 transient neuropraxia excluded), *Trott et al. (1999)* (`0/21` vs. `0/8`), *Scuderi et al. (2000)* (`0/15` per arm), and *Brañas & Moraga (2013)* (`4/330` vs. `3/100` asymmetries/irregularities requiring revision).
   - **Denominators, Sample-Unit Reconciliation, Subgroup Mapping & Variance Provenance:**
     - *Cohort-to-Arm Denominator Reconciliation (26 Studies):* Total cohort records across all 26 included comparative studies = **`98,435`** (incorporating the parallel-group `n = 28` cohort of *Goldman et al., 2011*); unique patients analyzed in the NMA synthesis axis = **`90,493`** (excluding `7,933` historical dry SAL records from *Triana et al., 2009*, `1` unenrolled/unanalyzed patient in *DiBernardo, 2010*, and `8` duplicate treated zones across `457` unique patients in *Kluska et al., 2024*); arm-level node entries plotted across the 16 nodes of `Figure 6` = **`90,772`** (accounting for split-body contralateral arms and cross-endpoint arms in *Cala Uribe et al., 2024*); total `GC` dataset across 24 reporting studies (`60` arms) = **`90,602`** evaluated study arms/treated sites across **`90,422`** unique patients (`2,318` major events; crude rate `2.56%`); and convergent `GC` MCMC dataset (`11` informative studies, `30` arms, excluding double-zero studies and 3 sparse cells `n < 5` in *Cala Uribe et al., 2024*) = **`89,998`** evaluated study arms/treated sites across **`89,951`** unique patients.
     - *Karmo et al. (2001):* Arm denominators (`38 UAL / 37 SAL`) follow published Table I (p. 244), noting the `37 UAL / 38 SAL` transposition in the abstract/results text (pp. 241, 243).
     - *Goldman et al. (2011):* Parallel-group quasi-randomized cohort (`28` patients; `14/arm`; `56` treated arms) is entered conservatively at the patient level (`n = 14/arm`).
     - *Cala Uribe et al. (2024):* In `PS` (`n = 630`), non-thermal `Power X` (`n = 8`) and `VASER+Power X` (`n = 20`) without MicroAire are mapped to `SAL` and `UAL+SAL` to preserve network connectivity; in `GC` (`n = 678`), `Power X` (`0/8`) is retained under `PAL`.
     - *Hunstad et al. (2018):* `AER` medians (`35.6` and `25.0 mL/min` settled fat) were uniformly scaled by `0.50` (`17.80 ± 4.45` and `12.50 ± 3.13`), which is mathematically scale-invariant under SMD (`Cohen's d`).
     - *Supplemental Table 4 Extraction Basis Clarification:* In *Araco et al. (2007)*, continuous SDs for `TOT`, `PE`, `Pain24h`, and `Pain7_14d` are derived via `Range/4`; in *Prado et al. (2006)*, `TOT` and sign-inverted `PE` are derived via `Wan/IQR`; in *Goldman et al. (2011)* (`STECR`, Table 3) and *Przylipiak et al. (2013)* (`TOT`, pp. 1195/1197), SDs are directly reported (`Direct`); and in *Nagy & Vanek (2012)* (`STECR`, `Pain`), *Scuderi et al. (2000)* (`NAH`), and disconnected *Chia et al. (2015)* (`STECR`), conservative variance imputation is applied where arm-level summary SDs were not tabulated.
