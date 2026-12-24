#!/usr/bin/env Rscript
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(gemtc)
  library(rjags)
  library(coda)
  library(igraph)
})

set.seed(2026)
in_dir <- "./inputs"
out_dir <- "./nma_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

run_gc_clean <- function(name, excl_study = NULL) {
  df <- read.csv(file.path(in_dir, "GC.csv"), stringsAsFactors = FALSE)
  if (!is.null(excl_study)) df <- df[df$study != excl_study, ]

  # 1. Exclude double-zero studies (0 events in all arms — Cochrane Handbook 10.4.4.1)
  st_events <- tapply(df$responders, df$study, sum)
  df <- df[df$study %in% names(st_events[st_events > 0]), ]

  # 2. Drop sparse sub-cells n < 5 in CalaUribe2024
  df <- df[df$sampleSize >= 5, ]

  # 3. Main connected component containing SAL
  studies <- unique(df$study)
  edges <- c()
  for (st in studies) {
    trts <- unique(df$treatment[df$study == st])
    if (length(trts) >= 2) {
      cmb <- combn(trts, 2)
      for (k in seq_len(ncol(cmb))) edges <- c(edges, cmb[1, k], cmb[2, k])
    }
  }
  g <- graph(edges, directed = FALSE)
  comp <- components(g)
  main_trts <- names(comp$membership[comp$membership == comp$membership["SAL"]])
  df <- df[df$treatment %in% main_trts, ]
  arm_cnt <- table(df$study)
  df <- df[df$study %in% names(arm_cnt[arm_cnt >= 2]), ]

  k_st <- length(unique(df$study))
  n_ar <- nrow(df)
  n_to <- sum(df$sampleSize)

  # 4. Standard Haldane-Anscombe 0.5 continuity correction on single-zero studies
  #    using normal-logOR arm-level (gemtc data.re or rounded +1/+2? No! gemtc supports
  #    exact binomial with weakly informative prior OR normal likelihood on log-odds!
  #    Even cleaner: gemtc::mtc.network(data.re = ...) with exact log-OR & SE from metafor::escalc(measure="OR", add=0.5, to="only0")!)
  # Wait: for multi-arm studies (e.g. CalaUribe2024, Scuderi2000), gemtc binomial with
  # continuity-adjusted counts (adding 0.5 -> multiplying counts by 1? JAGS dbin requires integers,
  # so standard Bayesian approach is weakly informative prior on d: om.scale = 1 -> N(0, 15^2) is still too wide;
  # setting re.prior = mtc.hy.prior and using log-OR data.re with add=0.5 for single-zero arms is exact!)
  # Let's build exact contrast-level data.re (with covariance std.err for multi-arm studies)!
  re_rows <- list()
  for (st in unique(df$study)) {
    sub <- df[df$study == st, ]
    has_zero <- any(sub$responders == 0 | sub$responders == sub$sampleSize)
    r <- sub$responders + if (has_zero) 0.5 else 0
    n <- sub$sampleSize + if (has_zero) 1.0 else 0
    # Choose reference arm (SAL if present, else first)
    ref_i <- if ("SAL" %in% sub$treatment) which(sub$treatment == "SAL")[1] else 1
    r0 <- r[ref_i]; n0 <- n[ref_i]
    var0 <- 1/r0 + 1/(n0 - r0)
    # Reference row
    if (nrow(sub) == 2) {
      re_rows[[length(re_rows) + 1]] <- data.frame(
        study = st, treatment = sub$treatment[ref_i], diff = NA, std.err = NA, stringsAsFactors = FALSE
      )
    } else {
      re_rows[[length(re_rows) + 1]] <- data.frame(
        study = st, treatment = sub$treatment[ref_i], diff = NA, std.err = sqrt(var0), stringsAsFactors = FALSE
      )
    }
    for (j in seq_len(nrow(sub))) {
      if (j == ref_i) next
      rj <- r[j]; nj <- n[j]
      lor <- log((rj / (nj - rj)) / (r0 / (n0 - r0)))
      se  <- sqrt(1/rj + 1/(nj - rj) + var0)
      re_rows[[length(re_rows) + 1]] <- data.frame(
        study = st, treatment = sub$treatment[j], diff = lor, std.err = se, stringsAsFactors = FALSE
      )
    }
  }
  data_re <- do.call(rbind, re_rows)

  net <- mtc.network(data.re = data_re)
  set.seed(2026)
  model <- mtc.model(
    net,
    type = "consistency",
    likelihood = "normal",
    link = "identity",
    linearModel = "random",
    hy.prior = mtc.hy.prior("std.dev", "dhnorm", 0, 1),
    n.chain = 4
  )
  set.seed(2026)
  res <- mtc.run(model, n.adapt = 20000, n.iter = 50000, thin = 10)
  sm <- summary(res)
  gd <- gelman.diag(res$samples, multivariate = FALSE)
  max_psrf <- max(gd$psrf[, "Upper C.I."], na.rm = TRUE)

  sink(file.path(out_dir, paste0(name, "_summary.txt")))
  cat("=== OUTCOME:", name, "(OR — Contrast-Based NMA with 0.5 Haldane-Anscombe Continuity Correction on Single-Zero Studies) ===\n")
  cat("Studies:", k_st, "| Arms:", n_ar, "| Total n:", n_to, "\n\n")
  print(sm)
  cat("\n=== GELMAN-RUBIN CONVERGENCE ===\n")
  print(gd)
  sink()

  rp <- rank.probability(res, preferredDirection = -1)
  sucra_vec <- sucra(rp)
  trts <- as.character(net$treatments$id)
  rel <- relative.effect(res, t1 = "SAL")
  rel_sm <- summary(rel)$summaries$quantiles

  vs_ref <- data.frame(treatment=character(), est=numeric(), lci=numeric(), uci=numeric(), sucra=numeric(), measure=character(), stringsAsFactors=FALSE)
  for (tr in trts) {
    if (tr == "SAL") next
    rn <- paste0("d.SAL.", tr)
    if (rn %in% rownames(rel_sm)) {
      vs_ref <- rbind(vs_ref, data.frame(
        treatment=tr,
        est=round(exp(rel_sm[rn, "50%"]), 2),
        lci=round(exp(rel_sm[rn, "2.5%"]), 2),
        uci=round(exp(rel_sm[rn, "97.5%"]), 2),
        sucra=round(as.numeric(sucra_vec[tr]) * 100, 1),
        measure="OR", stringsAsFactors=FALSE
      ))
    }
  }
  vs_ref <- rbind(vs_ref, data.frame(treatment="SAL", est=1.00, lci=NA, uci=NA, sucra=round(as.numeric(sucra_vec["SAL"])*100, 1), measure="OR", stringsAsFactors=FALSE))
  write.csv(vs_ref, file.path(out_dir, paste0(name, "_vs_SAL.csv")), row.names=FALSE)

  lt <- relative.effect.table(res)
  nt <- length(trts)
  lmat <- matrix("", nrow=nt, ncol=nt, dimnames=list(trts, trts))
  for (i in seq_len(nt)) {
    for (j in seq_len(nt)) {
      if (i == j) {
        lmat[i, j] <- paste0(trts[i], " (SUCRA ", round(as.numeric(sucra_vec[trts[i]]) * 100, 1), "%)")
      } else {
        v <- exp(lt[trts[i], trts[j], ])
        lmat[i, j] <- sprintf("%.2f (%.2f, %.2f)", v["50%"], v["2.5%"], v["97.5%"])
      }
    }
  }
  write.csv(lmat, file.path(out_dir, paste0(name, "_league.csv")), row.names=TRUE)

  qmat <- sm$summaries$quantiles
  cat(sprintf("DONE: %s | k=%d arms=%d n=%d | DIC=%.2f | tau=%.3f | max_PSRF=%.3f\n",
      name, k_st, n_ar, n_to, sm$DIC["DIC"], qmat["sd.d", "50%"], max_psrf))

  mf_path <- file.path(out_dir, "master_model_fit.csv")
  mf <- read.csv(mf_path, stringsAsFactors = FALSE)
  idx <- which(mf$outcome == name)
  if (length(idx) == 1) {
    mf$k_studies[idx] <- k_st
    mf$n_arms[idx]    <- n_ar
    mf$n_total[idx]   <- n_to
    mf$DIC[idx]       <- round(sm$DIC["DIC"], 2)
    mf$pD[idx]        <- round(sm$DIC["pD"], 2)
    mf$Dbar[idx]      <- round(sm$DIC["Dbar"], 2)
    mf$tau_med[idx]   <- round(qmat["sd.d", "50%"], 3)
    mf$tau_lci[idx]   <- round(qmat["sd.d", "2.5%"], 3)
    mf$tau_uci[idx]   <- round(qmat["sd.d", "97.5%"], 3)
    mf$max_psrf[idx]  <- round(max_psrf, 3)
  } else if (length(idx) == 0) {
    mf <- rbind(mf, data.frame(
      outcome   = name,
      k_studies = k_st,
      n_arms    = n_ar,
      n_total   = n_to,
      measure   = "OR",
      DIC       = round(sm$DIC["DIC"], 2),
      pD        = round(sm$DIC["pD"], 2),
      Dbar      = round(sm$DIC["Dbar"], 2),
      tau_med   = round(qmat["sd.d", "50%"], 3),
      tau_lci   = round(qmat["sd.d", "2.5%"], 3),
      tau_uci   = round(qmat["sd.d", "97.5%"], 3),
      max_psrf  = round(max_psrf, 3),
      stringsAsFactors = FALSE
    ))
  }
  write.csv(mf, mf_path, row.names = FALSE)
}

run_gc_clean("GC", NULL)
run_gc_clean("GC_excl_Saad2025", "Saad2025")
