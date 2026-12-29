#!/usr/bin/env Rscript
# Rebuild the clinical cohorts and compare the epithelial and contrast scores.

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

auto_proj <- tryCatch({
  fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(fa)) dirname(dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", fa[1])), mustWork = FALSE))) else getwd()
}, error = function(e) getwd())
args <- commandArgs(trailingOnly = TRUE)
DATA_ROOT <- if (length(args) >= 1) args[1] else Sys.getenv("MTOR_DATA_ROOT")
OUT_DIR   <- if (length(args) >= 2) args[2] else file.path(auto_proj, "independent_validation")
R7_ROOT   <- if (length(args) >= 3) args[3] else auto_proj
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

r1 <- file.path(DATA_ROOT, "cesc_specific_candidate_reboot_2026-07-28")
r2 <- file.path(DATA_ROOT, "cesc_crt_mitoxy_2026-07-28")

# 1. Reconstruct frozen module definitions from upstream perturbation + baseline discovery
#    (cross-checked against AF1 registry)
af1_p <- file.path(R7_ROOT, "submission_Human_Genomics/Additional_files/Additional_file_1_Frozen_Gene_Modules.csv")
if (file.exists(af1_p)) {
  af1 <- fread(af1_p)
  get_mod <- function(m) unique(af1[record_type == "Module_Registry" & module_or_screen == m, human_symbol])
} else {
  af1 <- fread(file.path(R7_ROOT, "results/01_frozen_gene_modules.tsv"))
  get_mod <- function(m) unique(af1[module == m, human_symbol])
}

mod_defs <- list(
  A    = get_mod("mTORC1_MetabCore"),
  M    = get_mod("Mtx_Mac"),
  E31  = get_mod("Mtx_Epi"),
  K    = get_mod("Mac_Marker"),
  CAF  = get_mod("CAF_Marker"),
  Pro  = get_mod("Prolif_Core"),
  X9   = get_mod("Hypoxia_NoOverlap"),
  MYC  = get_mod("MYC_NoOverlap"),
  ROS  = get_mod("ROS_Antiox"),
  ISR  = get_mod("ISR11_NoOverlap"),
  G5   = get_mod("mTOR_Glyco5"),
  L8   = get_mod("mTOR_Lipo8")
)
mod_defs$X10 <- sub("^HILPDA$", "C7orf68", mod_defs$X9)

# Load raw TCGA-CESC HiSeqV2 PANCAN matrix
hi <- fread(file.path(r1, "immune_therapy/TIDE_CESC_locked_axes_v1/data/raw/TCGA.CESC.sampleMap_HiSeqV2_PANCAN.gz"))
g_sym <- hi[[1]]
prim_cols <- grep("-01$", names(hi), value = TRUE)
expr_303 <- as.matrix(hi[, ..prim_cols])
rownames(expr_303) <- g_sym
stopifnot(ncol(expr_303) == 303L, !anyDuplicated(colnames(expr_303)))

# Gene-wise z-score across all 303 primary tumor profiles
gene_sd <- apply(expr_303, 1, sd, na.rm = TRUE)
gene_mu <- rowMeans(expr_303, na.rm = TRUE)
valid_g <- is.finite(gene_sd) & gene_sd > 1e-8
z_303 <- sweep(sweep(expr_303[valid_g, , drop = FALSE], 1, gene_mu[valid_g], "-"), 1, gene_sd[valid_g], "/")

score_bulk <- function(zmat, defs) {
  out <- data.table(sample = colnames(zmat))
  for (nm in names(defs)) {
    gs <- defs[[nm]]
    if (all(c("PKM", "PKM2") %in% gs)) {
      gs <- setdiff(gs, if ("PKM" %in% rownames(zmat)) "PKM2" else "PKM")
    }
    present <- intersect(gs, rownames(zmat))
    set(out, j = nm, value = colMeans(zmat[present, , drop = FALSE], na.rm = TRUE))
  }
  out[, `:=`(D = A - M, H = A - K)]
  out
}

sc_303 <- score_bulk(z_303, mod_defs)

# Merge TCGA-CDR survival, Xena clinicalMatrix (for primary therapy response), and ABSOLUTE
cdr <- fread(file.path(r1, "data/frozen_inputs/tcga_pancancer_survival__survival.tsv"), na.strings = c("", "NA"))
cdr_cesc <- cdr[`cancer type abbreviation` == "CESC", .(
  sample = sample,
  age = as.numeric(age_at_initial_pathologic_diagnosis),
  clinical_stage = clinical_stage,
  histological_type = histological_type,
  OS.time = as.numeric(OS.time),
  OS = as.integer(OS),
  PFI.time = as.numeric(PFI.time),
  PFI = as.integer(PFI)
)]

xena <- fread(file.path(r1, "manuscript_revision_v18_20260805_expert_major_revision/analysis/data/TCGA_CESC_Xena_clinicalMatrix.tsv"), na.strings = c("", "NA"))
resp_dt <- xena[, .(
  sample = sampleID,
  resp_raw = primary_therapy_outcome_success,
  non_CR = fifelse(primary_therapy_outcome_success == "Complete Remission/Response", 0L,
           fifelse(primary_therapy_outcome_success %in% c("Partial Remission/Response", "Progressive Disease", "Stable Disease"), 1L, NA_integer_))
)]
r7_tcga <- fread(file.path(R7_ROOT, "results/04_tcga_cesc_scores_and_clinical.tsv"), na.strings = c("", "NA"))

abs_dt <- fread(file.path(r1, "bulk_gate/TCGA_CESC_fixed11_v1/cache/TCGA_mastercalls.abs_tables_JSedit.fixed.txt"))
abs_dt <- unique(abs_dt[, .(sample = substr(array, 1, 15), purity = as.numeric(purity), ploidy = as.numeric(ploidy))], by = "sample")

tc <- merge(sc_303, cdr_cesc, by = "sample")
tc <- merge(tc, abs_dt, by = "sample", all.x = TRUE)
tc <- merge(tc, resp_dt, by = "sample", all.x = TRUE)
stopifnot(nrow(tc) == 302L)

tc[, stage_bin := fifelse(grepl("III|IV", clinical_stage), "III_IV",
                          fifelse(grepl("I|II", clinical_stage), "I_II", NA_character_))]
tc[, hist_grp := fifelse(grepl("Squamous", histological_type), "SCC",
                         fifelse(grepl("Adenocarcinoma", histological_type), "ADC", "Other"))]
tc[, hist_2 := fifelse(grepl("Squamous", histological_type), "SCC", "NonSCC")]

# Verify exact score reconstruction vs R7
score_diff <- max(abs(c(
  tc$A - r7_tcga[match(tc$sample, sample), mTORC1_MetabCore],
  tc$M - r7_tcga[match(tc$sample, sample), Mtx_Mac],
  tc$K - r7_tcga[match(tc$sample, sample), Mac_Marker],
  tc$D - r7_tcga[match(tc$sample, sample), mTOR_Mtx_Div]
)))
cat(sprintf("[iv01] Max abs score difference vs R7 across 302 patients: %.3e\n", score_diff))
stopifnot(score_diff < 1e-13)

# 2. Complete Denominator Flow Audit (303, 302, 295, 289, 283, 284, 210, 208)
base_covs <- c("age", "stage_bin", "hist_grp", "Pro", "CAF")
abs_covs  <- c("purity", "ploidy")
ok_base   <- complete.cases(tc[, ..base_covs])
ok_abs    <- complete.cases(tc[, ..abs_covs])
ok_283    <- ok_base & ok_abs
ok_284    <- ok_base & tc$OS.time > 0 & tc$PFI.time > 0
ok_210    <- !is.na(tc$non_CR)
ok_208    <- ok_base & ok_210

denom_list <- list(
  list("Primary_HiSeqV2_303", sc_303, NA_integer_, NA_integer_, NA_integer_, "Gene-wise z-score standardization reference"),
  list("Survival_CDR_302", tc, sum(tc$OS), sum(tc$PFI), sum(tc$non_CR, na.rm=TRUE), "Full survival-annotated cohort & 302-SD reference"),
  list("Baseline_Complete_295", tc[ok_base], sum(tc[ok_base]$OS), sum(tc[ok_base]$PFI), sum(tc[ok_base]$non_CR, na.rm=TRUE), "7 missing FIGO stage excluded; Base/Base+K/RoR cohort"),
  list("Positive_FollowUp_284", tc[ok_284], sum(tc[ok_284]$OS), sum(tc[ok_284]$PFI), sum(tc[ok_284]$non_CR, na.rm=TRUE), "11 zero-time censors excluded from n=295; TV-Cox & IPCW-RMST"),
  list("ABSOLUTE_Matched_289", tc[ok_abs], sum(tc[ok_abs]$OS), sum(tc[ok_abs]$PFI), sum(tc[ok_abs]$non_CR, na.rm=TRUE), "Purity/ploidy correlation & M2 partial-rank benchmark"),
  list("Joint_Complete_283", tc[ok_283], sum(tc[ok_283]$OS), sum(tc[ok_283]$PFI), sum(tc[ok_283]$non_CR, na.rm=TRUE), "Intersection of n=295 and n=289 (6 missing-stage in n=289 have 0 OS/PFI events)"),
  list("Response_Evaluable_210", tc[ok_210], sum(tc[ok_210]$OS), sum(tc[ok_210]$PFI), sum(tc[ok_210]$non_CR), "Apparent ROC & 210-SD univariable response"),
  list("Response_BaseComplete_208", tc[ok_208], sum(tc[ok_208]$OS), sum(tc[ok_208]$PFI), sum(tc[ok_208]$non_CR), "50x5-fold CV, 208-SD logit & two-stage IPW (87 of 295 missing: 86 blank + 1 conflict)")
)
denom_dt <- rbindlist(lapply(denom_list, function(x) {
  dsub <- x[[2]]
  data.table(
    subset_id = x[[1]], n = nrow(dsub),
    OS_events = x[[3]], PFI_events = x[[4]], nonCR_events = x[[5]],
    SD_A = sd(dsub$A), SD_M = sd(dsub$M), SD_D = sd(dsub$D),
    role = x[[6]]
  )
}))
fwrite(denom_dt, file.path(OUT_DIR, "iv01_tcga_denominator_flow.tsv"), sep = "\t")
print(denom_dt[, .(subset_id, n, OS_events, PFI_events, nonCR_events, round(SD_D, 5))])

# 3. Minimal Reproducible Counterexample: Empty-string vs NA stage import (289 vs 283)
r7_tsv_path <- file.path(R7_ROOT, "results/04_tcga_cesc_scores_and_clinical.tsv")
stage_import_audit <- rbindlist(lapply(list(
  list("fread_default_NA_only", "NA"),
  list("fread_empty_and_NA", c("", "NA"))
), function(cfg) {
  dt_in <- fread(r7_tsv_path, na.strings = cfg[[2]])
  dt_in[, z_D_302 := as.numeric(scale(mTOR_Mtx_Div))]
  f_str <- "Surv(OS.time, OS) ~ z_D_302 + age_at_initial_pathologic_diagnosis + stage_bin + hist_grp + scale(Prolif_Core) + scale(CAF_Marker) + scale(Mac_Marker) + ABSOLUTE_purity + ABSOLUTE_ploidy + scale(MYC_NoOverlap) + scale(ROS_Antiox) + scale(ISR11_NoOverlap)"
  warns <- character()
  fit <- withCallingHandlers(
    coxph(as.formula(f_str), data = dt_in),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }
  )
  s <- summary(fit)
  data.table(
    import_mode = cfg[[1]],
    n_stage_levels_in_fit = length(unique(dt_in[complete.cases(dt_in[, .(OS.time, OS, age_at_initial_pathologic_diagnosis, stage_bin, hist_grp, ABSOLUTE_purity, ABSOLUTE_ploidy)]), stage_bin])),
    fit_n = fit$n,
    fit_events = fit$nevent,
    n_slopes = length(coef(fit)),
    D_HR = s$conf.int["z_D_302", "exp(coef)"],
    D_CI_lo = s$conf.int["z_D_302", "lower .95"],
    D_CI_hi = s$conf.int["z_D_302", "upper .95"],
    D_P = s$coefficients["z_D_302", "Pr(>|z|)"],
    AIC = AIC(fit),
    logLik = as.numeric(logLik(fit)),
    warnings = if (length(warns)) paste(warns, collapse = " | ") else "NONE"
  )
}))
fwrite(stage_import_audit, file.path(OUT_DIR, "iv01_stage_empty_string_counterexample.tsv"), sep = "\t")
print(stage_import_audit[, .(import_mode, fit_n, fit_events, n_slopes, D_HR, D_P, AIC, warnings)])

# 4. Variance Decomposition of D = A - M & 3,000-Bootstrap CIs
var_stats <- function(d) {
  vA <- var(d$A); vM <- var(d$M); vD <- var(d$D); cAM <- cov(d$A, d$M)
  c(
    SD_A = sd(d$A), SD_M = sd(d$M), SD_D = sd(d$D),
    share_VarA = vA / vD,
    share_VarM = vM / vD,
    share_neg2CovAM = -2 * cAM / vD,
    equal_split_share_A = cov(d$D, d$A) / vD,
    R2_D_on_A = cor(d$D, d$A)^2,
    r_DA = cor(d$D, d$A),
    r_DM = cor(d$D, d$M),
    r_AM = cor(d$A, d$M)
  )
}
set.seed(20260801)
obs_v <- var_stats(tc)
boot_v <- replicate(3000L, var_stats(tc[sample.int(nrow(tc), replace = TRUE)]))
var_dt <- data.table(
  cohort = "TCGA_CESC_302",
  metric = names(obs_v),
  estimate = as.numeric(obs_v),
  boot_lo95 = apply(boot_v, 1, quantile, 0.025),
  boot_hi95 = apply(boot_v, 1, quantile, 0.975)
)
fwrite(var_dt, file.path(OUT_DIR, "iv01_D_variance_decomposition.tsv"), sep = "\t")

# 5. Identical-Patient Cox Models: A, M, D, Free A+M, H & Standardized Constraint Test
z302 <- function(v) (v - mean(v)) / sd(v)
tc_z <- copy(tc)
for (v in c("A", "M", "D", "H", "K", "Pro", "CAF", "MYC", "ROS", "ISR", "X9")) {
  tc_z[[paste0("z_", v)]] <- z302(tc[[v]])
}

adj_tiers <- list(
  Univ    = character(),
  Base    = c("age", "stage_bin", "hist_grp", "z_Pro", "z_CAF"),
  BaseK   = c("age", "stage_bin", "hist_grp", "z_Pro", "z_CAF", "z_K"),
  Joint13 = c("age", "stage_bin", "hist_grp", "z_Pro", "z_CAF", "z_K", "purity", "ploidy", "z_MYC", "z_ROS", "z_ISR"),
  Joint14 = c("age", "stage_bin", "hist_grp", "z_Pro", "z_CAF", "z_K", "purity", "ploidy", "z_MYC", "z_ROS", "z_ISR", "z_X9")
)
score_models <- list(A = "z_A", M = "z_M", D = "z_D", AM = c("z_A", "z_M"), H = "z_H")

cox_rows <- list()
lrt_rows <- list()
wald_constraint_rows <- list()

for (ep in c("OS", "PFI")) {
  tcol <- paste0(ep, ".time")
  for (tier in names(adj_tiers)) {
    covs <- adj_tiers[[tier]]
    cc <- complete.cases(tc_z[, c(tcol, ep, covs), with = FALSE])
    dsub <- tc_z[cc]
    fits <- list()
    for (mname in names(score_models)) {
      terms <- score_models[[mname]]
      f <- reformulate(c(terms, covs), response = sprintf("Surv(%s, %s)", tcol, ep))
      fit <- coxph(f, data = dsub, x = TRUE, y = TRUE)
      fits[[mname]] <- fit
      ph_tbl <- cox.zph(fit, terms = FALSE)$table
      b <- coef(fit)[terms]
      se <- sqrt(diag(vcov(fit)))[terms]
      raw_names <- sub("^z_", "", terms)
      sd_ratio <- sapply(raw_names, function(rn) sd(dsub[[rn]]) / sd(tc[[rn]]))
      cox_rows[[length(cox_rows) + 1L]] <- data.table(
        endpoint = ep, tier = tier, model = mname, term = raw_names,
        n = fit$n, events = fit$nevent, n_slopes = length(coef(fit)),
        HR_302SD = exp(b), lo_302SD = exp(b - qnorm(0.975) * se), hi_302SD = exp(b + qnorm(0.975) * se),
        HR_withinSD = exp(b * sd_ratio), lo_withinSD = exp((b - qnorm(0.975) * se) * sd_ratio), hi_withinSD = exp((b + qnorm(0.975) * se) * sd_ratio),
        p_wald = 2 * pnorm(-abs(b / se)),
        AIC = AIC(fit), concordance = summary(fit)$concordance[1],
        PH_term_p = ph_tbl[terms, "p"], PH_global_p = ph_tbl["GLOBAL", "p"]
      )
    }
    # Nested 1-df LRTs against free A+M
    for (red in c("A", "D", "M")) {
      lr_stat <- as.numeric(2 * (logLik(fits$AM) - logLik(fits[[red]])))
      lrt_rows[[length(lrt_rows) + 1L]] <- data.table(
        endpoint = ep, tier = tier, reduced = red, full = "AM",
        n = fits$AM$n, events = fits$AM$nevent,
        LR_chisq_1df = lr_stat, p_LRT = pchisq(lr_stat, df = 1, lower.tail = FALSE),
        AIC_reduced = AIC(fits[[red]]), AIC_full = AIC(fits$AM),
        delta_AIC = AIC(fits$AM) - AIC(fits[[red]])
      )
    }
    # Exact vs mis-scaled standardized constraint test in Joint13 & Joint14
    if (tier %in% c("Joint13", "Joint14", "BaseK")) {
      b2 <- coef(fits$AM)[c("z_A", "z_M")]
      V2 <- vcov(fits$AM)[c("z_A", "z_M"), c("z_A", "z_M")]
      w_true <- c(1 / sd(tc$A), 1 / sd(tc$M))
      w_mis  <- c(1, 1)
      for (w_tag in c("Exact_D_raw_bA_over_sdA_plus_bM_over_sdM", "MisScaled_zA_minus_zM_bA_plus_bM")) {
        w <- if (startsWith(w_tag, "Exact")) w_true else w_mis
        est <- sum(w * b2)
        se_w <- sqrt(as.numeric(t(w) %*% V2 %*% w))
        wald_constraint_rows[[length(wald_constraint_rows) + 1L]] <- data.table(
          endpoint = ep, tier = tier, constraint = w_tag,
          n = fits$AM$n, events = fits$AM$nevent,
          est = est, se = se_w, wald_chisq = (est / se_w)^2,
          p_wald = 2 * pnorm(-abs(est / se_w))
        )
      }
    }
  }
}
cox_dt <- rbindlist(cox_rows)
lrt_dt <- rbindlist(lrt_rows)
wald_dt <- rbindlist(wald_constraint_rows)
fwrite(cox_dt, file.path(OUT_DIR, "iv01_cox_A_M_D_AM_comparison.tsv"), sep = "\t")
fwrite(lrt_dt, file.path(OUT_DIR, "iv01_nested_LRT_A_M_D_vs_AM.tsv"), sep = "\t")
fwrite(wald_dt, file.path(OUT_DIR, "iv01_standardized_constraint_wald.tsv"), sep = "\t")

cat("\n[iv01] Joint13 & Joint14 A vs D vs free M summary:\n")
print(cox_dt[tier %in% c("Joint13", "Joint14") & ((model == "A" & term == "A") | (model == "D" & term == "D") | (model == "AM" & term == "M")),
             .(endpoint, tier, model, term, n, events, round(HR_302SD, 3), round(lo_302SD, 3), round(hi_302SD, 3), signif(p_wald, 4), round(AIC, 2))])
cat("\n[iv01] Exact vs Mis-scaled constraint Wald vs LRT:\n")
print(merge(wald_dt[tier == "Joint13"], lrt_dt[tier == "Joint13" & reduced == "D", .(endpoint, LR_chisq_1df, p_LRT)], by = "endpoint"))

# 6. Same-Patient 4-Model Direct Comparison of R(D) vs R(A)
#    Cross-verified by BOTH (i) per-patient dfbeta influence differences and
#    (ii) unified 4-stratum stacked Cox with cluster(sample)!
fit_ror_single <- function(score_col, hyp_col, tier_covs, d_all) {
  cc <- complete.cases(d_all[, c("OS.time", "OS", "PFI.time", "PFI", tier_covs), with = FALSE])
  u <- copy(d_all[cc])
  u[, S := (get(score_col) - mean(d_all[[score_col]])) / sd(d_all[[score_col]])]
  u[, X := (get(hyp_col)   - mean(d_all[[hyp_col]]))   / sd(d_all[[hyp_col]])]

  f_os  <- coxph(reformulate(c("S", "X", tier_covs), response = "Surv(OS.time, OS)"), data = u, x = TRUE)
  f_pfi <- coxph(reformulate(c("S", "X", tier_covs), response = "Surv(PFI.time, PFI)"), data = u, x = TRUE)

  b_os  <- unname(coef(f_os)["X"]  - coef(f_os)["S"])
  b_pfi <- unname(coef(f_pfi)["X"] - coef(f_pfi)["S"])
  inf_os  <- residuals(f_os,  type = "dfbeta")[, 2] - residuals(f_os,  type = "dfbeta")[, 1]
  inf_pfi <- residuals(f_pfi, type = "dfbeta")[, 2] - residuals(f_pfi, type = "dfbeta")[, 1]

  log_ror <- b_os - b_pfi
  infl    <- inf_os - inf_pfi
  se      <- sqrt(sum(infl^2))
  list(sample = u$sample, n = nrow(u), OS = f_os$nevent, PFI = f_pfi$nevent,
       log_ror = log_ror, se = se, infl = infl, u = u)
}

compare_ror_pair <- function(s_left, s_right, hyp_col, tier_name, tier_covs) {
  L <- fit_ror_single(s_left,  hyp_col, tier_covs, tc_z)
  R <- fit_ror_single(s_right, hyp_col, tier_covs, tc_z)
  stopifnot(identical(L$sample, R$sample))
  diff_log <- L$log_ror - R$log_ror
  se_dfbeta <- sqrt(sum((L$infl - R$infl)^2))

  # Cross-check via 4-stratum stacked Cox with patient-clustered sandwich vcov!
  mk_stack <- function(u_in, s_col, tag) {
    s_z <- (u_in[[s_col]] - mean(tc_z[[s_col]])) / sd(tc_z[[s_col]])
    x_z <- (u_in[[hyp_col]] - mean(tc_z[[hyp_col]])) / sd(tc_z[[hyp_col]])
    rbind(
      cbind(u_in[, c("sample", tier_covs), with = FALSE], t_ev = u_in$OS.time,  ev = u_in$OS,  S = s_z, X = x_z, strat = paste0(tag, "_OS")),
      cbind(u_in[, c("sample", tier_covs), with = FALSE], t_ev = u_in$PFI.time, ev = u_in$PFI, S = s_z, X = x_z, strat = paste0(tag, "_PFI"))
    )
  }
  st4 <- rbind(mk_stack(L$u, s_left, "L"), mk_stack(R$u, s_right, "R"))
  st4[, strat := factor(strat, levels = c("L_OS", "L_PFI", "R_OS", "R_PFI"))]
  rhs_terms <- paste(c("S:strat", "X:strat", paste0(tier_covs, ":strat")), collapse = " + ")
  f4 <- coxph(as.formula(paste("Surv(t_ev, ev) ~ strata(strat) +", rhs_terms)),
              data = st4, cluster = sample, robust = TRUE)
  cf <- coef(f4); vc <- vcov(f4)
  # Contrast: (X_LOS - S_LOS) - (X_LPFI - S_LPFI) - [(X_ROS - S_ROS) - (X_RPFI - S_RPFI)]
   pick <- function(prefix, st) grep(paste0("^", prefix, ":strat", st, "$|^strat", st, ":", prefix, "$"), names(cf))
  cvec <- numeric(length(cf))
  cvec[pick("X", "L_OS")]  <-  1; cvec[pick("S", "L_OS")]  <- -1
  cvec[pick("X", "L_PFI")] <- -1; cvec[pick("S", "L_PFI")] <-  1
  cvec[pick("X", "R_OS")]  <- -1; cvec[pick("S", "R_OS")]  <-  1
  cvec[pick("X", "R_PFI")] <-  1; cvec[pick("S", "R_PFI")] <- -1
  est_st4 <- sum(cvec * cf)
  se_st4  <- sqrt(as.numeric(t(cvec) %*% vc %*% cvec))

  data.table(
    left = s_left, right = s_right, hypoxia = hyp_col, tier = tier_name,
    n = L$n, OS_events = L$OS, PFI_events = L$PFI,
    RoR_left = exp(L$log_ror), RoR_left_lo = exp(L$log_ror - qnorm(0.975) * L$se), RoR_left_hi = exp(L$log_ror + qnorm(0.975) * L$se), RoR_left_P = 2 * pnorm(-abs(L$log_ror / L$se)),
    RoR_right = exp(R$log_ror), RoR_right_lo = exp(R$log_ror - qnorm(0.975) * R$se), RoR_right_hi = exp(R$log_ror + qnorm(0.975) * R$se), RoR_right_P = 2 * pnorm(-abs(R$log_ror / R$se)),
    ratio_left_over_right = exp(diff_log),
    ratio_lo95 = exp(diff_log - qnorm(0.975) * se_dfbeta),
    ratio_hi95 = exp(diff_log + qnorm(0.975) * se_dfbeta),
    p_direct = 2 * pnorm(-abs(diff_log / se_dfbeta)),
    max_diff_dfbeta_vs_4stratum_se = abs(se_dfbeta - se_st4)
  )
}

ror_direct_dt <- rbindlist(list(
  compare_ror_pair("D",  "A",  "X9",  "BaseK",   adj_tiers$BaseK),
  compare_ror_pair("D",  "A",  "X10", "BaseK",   adj_tiers$BaseK),
  compare_ror_pair("D",  "A",  "X9",  "ABS",     c("age", "stage_bin", "hist_grp", "z_Pro", "z_CAF", "z_K", "purity", "ploidy")),
  compare_ror_pair("D",  "A",  "X9",  "Joint13", adj_tiers$Joint13),
  compare_ror_pair("L8", "G5", "X9",  "BaseK",   adj_tiers$BaseK)
))
fwrite(ror_direct_dt, file.path(OUT_DIR, "iv01_same_patient_4model_RoR_direct.tsv"), sep = "\t")
cat("\n[iv01] Same-patient 4-model R(D) vs R(A) direct comparison:\n")
print(ror_direct_dt[, .(left, right, hypoxia, tier, n, round(RoR_left, 4), round(RoR_right, 4),
                        round(ratio_left_over_right, 4), round(ratio_lo95, 4), round(ratio_hi95, 4),
                        signif(p_direct, 4), signif(max_diff_dfbeta_vs_4stratum_se, 3))])
cat("[iv01] DONE.\n")
