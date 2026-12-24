#!/usr/bin/env Rscript
# ==============================================================================
# BAYESIAN NETWORK META-ANALYSIS (ASJ 2026)
# R 4.3.3 + JAGS 4.3.2 + gemtc 1.1.2 + metafor 5.2.1
# Reproducible Seed: set.seed(2026)
# ==============================================================================

.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(gemtc)
  library(rjags)
  library(coda)
  library(metafor)
  library(igraph)
})

set.seed(2026)

in_dir <- "./inputs"
out_dir <- "./nma_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

get_main_component <- function(df, ref_trt = "SAL") {
  studies <- unique(df$study)
  edges <- c()
  for (st in studies) {
    trts <- unique(df$treatment[df$study == st])
    if (length(trts) >= 2) {
      cmb <- combn(trts, 2)
      for (k in seq_len(ncol(cmb))) {
        edges <- c(edges, cmb[1, k], cmb[2, k])
      }
    }
  }
  g <- graph(edges, directed = FALSE)
  comp <- components(g)
  target_comp <- if (ref_trt %in% names(comp$membership)) comp$membership[ref_trt] else which.max(comp$csize)
  main_trts <- names(comp$membership[comp$membership == target_comp])
  list(
    main = df[df$treatment %in% main_trts, ],
    disc = df[!(df$treatment %in% main_trts), ]
  )
}

# Outcome specifications
# direction: -1 means LOWER is better (e.g., pain, time, fatigue, blood loss, complications)
#             1 means HIGHER is better (e.g., AER, STECR, PE, PS)
specs <- list(
  list(name="SPWI",      file="SPWI.csv",      type="cont", lik="normal", link="identity", smd=FALSE, dir=-1, ref="SAL"),
  list(name="AER",       file="AER.csv",       type="cont", lik="normal", link="identity", smd=FALSE, dir= 1, ref="SAL"),
  list(name="TOT",       file="TOT.csv",       type="cont", lik="normal", link="identity", smd=FALSE, dir=-1, ref="SAL"),
  list(name="NAH",       file="NAH.csv",       type="cont", lik="normal", link="identity", smd=FALSE, dir=-1, ref="SAL"),
  list(name="STECR",     file="STECR.csv",     type="cont", lik="normal", link="identity", smd=TRUE,  dir= 1, ref="SAL"),
  list(name="PE",        file="PE.csv",        type="cont", lik="normal", link="identity", smd=TRUE,  dir= 1, ref="SAL"),
  list(name="PS",        file="PS.csv",        type="cont", lik="normal", link="identity", smd=TRUE,  dir= 1, ref="SAL"),
  list(name="SRR",       file="SRR.csv",       type="bin",  lik="binom",  link="logit",    smd=FALSE, dir=-1, ref="SAL"),
  list(name="Pain24h",   file="Pain24h.csv",   type="cont", lik="normal", link="identity", smd=FALSE, dir=-1, ref="SAL"),
  list(name="Pain7_14d", file="Pain7_14d.csv", type="cont", lik="normal", link="identity", smd=FALSE, dir=-1, ref="SAL")
)

# Helper: compute SMD arm-level data (Cohen's d (standardized by study pooled SD))
# gemtc supports smd directly via mtc.network? Actually gemtc uses mean/std.dev/sampleSize for MD.
# For SMD in gemtc, standard approach is dividing each arm's mean and std.dev by the study's pooled SD!
standardize_to_smd <- function(df) {
  studies <- unique(df$study)
  out <- df
  for (st in studies) {
    idx <- which(df$study == st)
    n_i <- df$sampleSize[idx]
    sd_i <- df$std.dev[idx]
    sp <- sqrt(sum((n_i - 1) * (sd_i^2)) / sum(n_i - 1))
    if (is.na(sp) || sp <= 0) sp <- 1
    out$mean[idx] <- df$mean[idx] / sp
    out$std.dev[idx] <- df$std.dev[idx] / sp
  }
  out
}

master_fit <- data.frame(
  outcome=character(), k_studies=integer(), n_arms=integer(), n_total=integer(),
  measure=character(), DIC=numeric(), pD=numeric(), Dbar=numeric(),
  tau_med=numeric(), tau_lci=numeric(), tau_uci=numeric(), max_psrf=numeric(),
  stringsAsFactors=FALSE
)

for (sp in specs) {
  cat("\n====================================================\n")
  cat("Running BAYESIAN NMA:", sp$name, "\n")
  df <- read.csv(file.path(in_dir, sp$file), stringsAsFactors=FALSE)
  cc <- get_main_component(df, sp$ref)
  if (nrow(cc$disc) > 0) {
    cat("  Note: Disconnected study/arms saved separately:", paste(unique(cc$disc$study), collapse=", "), "\n")
    write.csv(cc$disc, file.path(out_dir, paste0(sp$name, "_disconnected_arms.csv")), row.names=FALSE)
  }
  df <- cc$main
  k_st <- length(unique(df$study))
  n_ar <- nrow(df)
  n_to <- sum(df$sampleSize)

  if (sp$type == "cont") {
    data_ab <- df[, c("study", "treatment", "mean", "std.dev", "sampleSize")]
    if (sp$smd) {
      data_ab <- standardize_to_smd(data_ab)
      meas <- "SMD"
    } else {
      meas <- "MD"
    }
  } else {
    data_ab <- df[, c("study", "treatment", "responders", "sampleSize")]
    meas <- "OR"
  }

  net <- mtc.network(data.ab = data_ab)
  # Check if network is connected; if disconnected, keep main component containing ref
  set.seed(2026)
  model <- mtc.model(
    net,
    type = "consistency",
    likelihood = sp$lik,
    link = sp$link,
    linearModel = "random",
    n.chain = 4
  )

  set.seed(2026)
  res <- mtc.run(model, n.adapt = 20000, n.iter = 50000, thin = 10)
  sm <- summary(res)
  gd <- gelman.diag(res$samples, multivariate = FALSE)
  max_psrf <- max(gd$psrf[, "Upper C.I."], na.rm = TRUE)

  # Save full text summary
  sink(file.path(out_dir, paste0(sp$name, "_summary.txt")))
  cat("=== OUTCOME:", sp$name, "(", meas, ") ===\n")
  cat("Studies:", k_st, "| Arms:", n_ar, "| Total n:", n_to, "\n\n")
  print(sm)
  cat("\n=== GELMAN-RUBIN CONVERGENCE ===\n")
  print(gd)
  sink()

  # Extract DIC & tau
  dic_val  <- sm$DIC["DIC"]
  pd_val   <- sm$DIC["pD"]
  dbar_val <- sm$DIC["Dbar"]
  qmat <- sm$summaries$quantiles
  if ("sd.d" %in% rownames(qmat)) {
    tau_med <- qmat["sd.d", "50%"]
    tau_lci <- qmat["sd.d", "2.5%"]
    tau_uci <- qmat["sd.d", "97.5%"]
  } else {
    tau_med <- NA; tau_lci <- NA; tau_uci <- NA
  }

  master_fit <- rbind(master_fit, data.frame(
    outcome=sp$name, k_studies=k_st, n_arms=n_ar, n_total=n_to,
    measure=meas, DIC=round(dic_val, 2), pD=round(pd_val, 2), Dbar=round(dbar_val, 2),
    tau_med=round(tau_med, 3), tau_lci=round(tau_lci, 3), tau_uci=round(tau_uci, 3),
    max_psrf=round(max_psrf, 3), stringsAsFactors=FALSE
  ))

  # SUCRA
  rp <- rank.probability(res, preferredDirection = sp$dir)
  sucra_vec <- sucra(rp)

  # Relative effects vs SAL
  trts <- as.character(net$treatments$id)
  ref_trt <- if (sp$ref %in% trts) sp$ref else trts[1]
  rel <- relative.effect(res, t1 = ref_trt)
  rel_sm <- summary(rel)$summaries$quantiles

  vs_ref <- data.frame(
    treatment=character(), est=numeric(), lci=numeric(), uci=numeric(),
    sucra=numeric(), measure=character(), stringsAsFactors=FALSE
  )
  for (tr in trts) {
    if (tr == ref_trt) next
    rn <- paste0("d.", ref_trt, ".", tr)
    if (rn %in% rownames(rel_sm)) {
      e50 <- rel_sm[rn, "50%"]
      e02 <- rel_sm[rn, "2.5%"]
      e97 <- rel_sm[rn, "97.5%"]
      if (meas == "OR") {
        e50 <- exp(e50); e02 <- exp(e02); e97 <- exp(e97)
      }
      vs_ref <- rbind(vs_ref, data.frame(
        treatment=tr, est=round(e50, 2), lci=round(e02, 2), uci=round(e97, 2),
        sucra=round(as.numeric(sucra_vec[tr]) * 100, 1), measure=meas,
        stringsAsFactors=FALSE
      ))
    }
  }
  # Add reference row SUCRA
  vs_ref <- rbind(vs_ref, data.frame(
    treatment=ref_trt, est=if(meas=="OR") 1.00 else 0.00, lci=NA, uci=NA,
    sucra=round(as.numeric(sucra_vec[ref_trt]) * 100, 1), measure=meas,
    stringsAsFactors=FALSE
  ))
  write.csv(vs_ref, file.path(out_dir, paste0(sp$name, "_vs_SAL.csv")), row.names=FALSE)

  # Full League Table matrix (row vs column)
  lt <- relative.effect.table(res)
  # Format as "med (lci, uci)"
  nt <- length(trts)
  lmat <- matrix("", nrow=nt, ncol=nt, dimnames=list(trts, trts))
  for (i in seq_len(nt)) {
    for (j in seq_len(nt)) {
      if (i == j) {
        lmat[i, j] <- paste0(trts[i], " (SUCRA ", round(as.numeric(sucra_vec[trts[i]]) * 100, 1), "%)")
      } else {
        v <- lt[trts[i], trts[j], ]
        if (meas == "OR") v <- exp(v)
        lmat[i, j] <- sprintf("%.2f (%.2f, %.2f)", v["50%"], v["2.5%"], v["97.5%"])
      }
    }
  }
  write.csv(lmat, file.path(out_dir, paste0(sp$name, "_league.csv")), row.names=TRUE)
  cat("DONE:", sp$name, "| DIC:", round(dic_val, 2), "| tau:", round(tau_med, 3), "| max_PSRF:", round(max_psrf, 3), "\n")
}

# Single-study pairwise SHDI (Karmo 2001)
cat("\nRunning Pairwise SHDI (Karmo 2001)...\n")
shdi_df <- read.csv(file.path(in_dir, "SHDI.csv"), stringsAsFactors=FALSE)
ual <- shdi_df[shdi_df$treatment == "UAL_SAL", ]
sal <- shdi_df[shdi_df$treatment == "SAL", ]
es <- escalc(measure="MD", m1i=ual$mean, sd1i=ual$std.dev, n1i=ual$sampleSize,
             m2i=sal$mean, sd2i=sal$std.dev, n2i=sal$sampleSize)
md_est <- as.numeric(es$yi)
md_se  <- sqrt(as.numeric(es$vi))
shdi_out <- data.frame(
  treatment=c("UAL_SAL", "SAL"),
  est=c(round(md_est, 2), 0.00),
  lci=c(round(md_est - 1.96 * md_se, 2), NA),
  uci=c(round(md_est + 1.96 * md_se, 2), NA),
  sucra=c(NA, NA),
  measure=c("MD", "MD"),
  stringsAsFactors=FALSE
)
write.csv(shdi_out, file.path(out_dir, "SHDI_vs_SAL.csv"), row.names=FALSE)

master_fit <- rbind(master_fit, data.frame(
  outcome="SHDI", k_studies=1, n_arms=2, n_total=75,
  measure="MD (Pairwise)", DIC=NA, pD=NA, Dbar=NA,
  tau_med=NA, tau_lci=NA, tau_uci=NA, max_psrf=NA, stringsAsFactors=FALSE
))

write.csv(master_fit, file.path(out_dir, "master_model_fit.csv"), row.names=FALSE)
cat("\nStage 1 completed (10 NMA outcomes + pairwise SHDI). Run fix_gc_convergence.R next.\n")
