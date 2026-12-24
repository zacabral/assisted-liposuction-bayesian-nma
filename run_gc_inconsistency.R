#!/usr/bin/env Rscript
# ==============================================================================
# Stage 3: Global & Local Network Inconsistency Diagnostics for GC
# Unrelated Mean Effects (UME) Model + Bayesian Node-Splitting
# Coherent with fix_gc_convergence.R (R v4.3.3 / gemtc 1.1.2 / JAGS 4.3.2)
# Target metrics (Supplemental Table 1, Panel B):
#   Consistency DIC = 35.87 | UME DIC = 36.22 | delta DIC (UME - Cons) = +0.35
#   Node-splitting: LAL+SAL vs PAL (P = .272); LAL+SAL vs UAL+SAL (P = .679)
# ==============================================================================

suppressPackageStartupMessages({
  library(gemtc)
  library(coda)
})

set.seed(2026)

in_dir  <- "./inputs"
out_dir <- "./nma_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Load GC dataset and apply identical pre-processing as fix_gc_convergence.R
df <- read.csv(file.path(in_dir, "GC.csv"), stringsAsFactors = FALSE)

# Exclude double-zero studies (Cochrane Handbook §10.4.4.1)
study_ev <- tapply(df$responders, df$study, sum)
keep_studies <- names(study_ev[study_ev > 0])
df <- df[df$study %in% keep_studies, ]

# Exclude sparse/complete-separation sub-cells (n < 5) in CalaUribe2024
df <- df[!(df$study == "CalaUribe2024" & df$sampleSize < 5), ]

# Contrast-based log-OR formulation with Haldane-Anscombe 0.5 continuity correction
# on single-zero studies (identical to Stage 2 primary GC model)
build_contrasts <- function(dat) {
  out <- list()
  for (st in unique(dat$study)) {
    sub <- dat[dat$study == st, ]
    if ("SAL" %in% sub$treatment) {
      ref_idx <- which(sub$treatment == "SAL")[1]
    } else {
      ref_idx <- 1
    }
    has_zero <- any(sub$responders == 0 | sub$responders == sub$sampleSize)
    cc <- if (has_zero) 0.5 else 0.0
    r0 <- sub$responders[ref_idx] + cc
    n0 <- sub$sampleSize[ref_idx] + 2 * cc
    base_se <- sqrt(1 / r0 + 1 / (n0 - r0))
    rows <- data.frame(
      study = st,
      treatment = sub$treatment[ref_idx],
      diff = NA_real_,
      std.err = if (nrow(sub) == 2) NA_real_ else base_se,
      stringsAsFactors = FALSE
    )
    for (j in seq_len(nrow(sub))) {
      if (j == ref_idx) next
      r1 <- sub$responders[j] + cc
      n1 <- sub$sampleSize[j] + 2 * cc
      lor <- log((r1 / (n1 - r1)) / (r0 / (n0 - r0)))
      se  <- sqrt(1 / r1 + 1 / (n1 - r1) + 1 / r0 + 1 / (n0 - r0))
      rows <- rbind(rows, data.frame(
        study = st,
        treatment = sub$treatment[j],
        diff = lor,
        std.err = se,
        stringsAsFactors = FALSE
      ))
    }
    out[[st]] <- rows
  }
  do.call(rbind, out)
}

gc_rel <- build_contrasts(df)
net_gc <- mtc.network(data.re = gc_rel)

# 2. Consistency Model vs. Unrelated Mean Effects (UME) Model
hy_prior <- mtc.hy.prior(type = "std.dev", distr = "dhnorm", 0, 1)

set.seed(2026)
mod_cons <- mtc.model(net_gc, type = "consistency", likelihood = "normal", link = "identity",
                      linearModel = "random", hy.prior = hy_prior, n.chain = 4)
set.seed(2026)
res_cons <- mtc.run(mod_cons, n.adapt = 20000, n.iter = 50000, thin = 10)

set.seed(2026)
mod_ume  <- mtc.model(net_gc, type = "ume", likelihood = "normal", link = "identity",
                      linearModel = "random", hy.prior = hy_prior, n.chain = 4)
set.seed(2026)
res_ume  <- mtc.run(mod_ume, n.adapt = 20000, n.iter = 50000, thin = 10)

dic_cons <- summary(res_cons)$DIC["DIC"]
dic_ume  <- summary(res_ume)$DIC["DIC"]
delta_dic <- as.numeric(dic_ume - dic_cons)

cat(sprintf("Consistency DIC: %.2f | UME DIC: %.2f | delta DIC (UME - Cons): %+.2f\n",
            dic_cons, dic_ume, delta_dic))

# 3. Local Inconsistency: Bayesian Node-Splitting on Closed Loops
ns_comps <- mtc.nodesplit.comparisons(net_gc)
set.seed(2026)
res_ns <- mtc.nodesplit(net_gc, comparisons = ns_comps,
                        likelihood = "normal", link = "identity",
                        linearModel = "random", hy.prior = hy_prior,
                        n.chain = 4, n.adapt = 20000, n.iter = 50000, thin = 10)

ns_sum <- summary(res_ns)
capture.output(ns_sum, file = file.path(out_dir, "GC_inconsistency_nodesplit.txt"))

write.csv(
  data.frame(
    outcome = "GC",
    consistency_DIC = round(as.numeric(dic_cons), 2),
    ume_DIC = round(as.numeric(dic_ume), 2),
    delta_DIC_UME_minus_Cons = round(delta_dic, 2)
  ),
  file = file.path(out_dir, "GC_inconsistency_UME.csv"),
  row.names = FALSE
)
cat("[OK] GC UME and Node-Splitting diagnostics written to ./nma_results/\n")
