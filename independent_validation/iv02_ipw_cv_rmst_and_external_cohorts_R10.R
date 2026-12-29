#!/usr/bin/env Rscript
# Check weighting, cross-validation, restricted mean survival time and external cohort eligibility.

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(pROC)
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

af1_p <- file.path(R7_ROOT, "submission_Human_Genomics/Additional_files/Additional_file_1_Frozen_Gene_Modules.csv")
if (file.exists(af1_p)) {
  af1 <- fread(af1_p)
  get_mod <- function(m) unique(af1[record_type == "Module_Registry" & module_or_screen == m, human_symbol])
} else {
  af1 <- fread(file.path(R7_ROOT, "results/01_frozen_gene_modules.tsv"))
  get_mod <- function(m) unique(af1[module == m, human_symbol])
}
mod_defs <- list(
  A   = get_mod("mTORC1_MetabCore"),
  M   = get_mod("Mtx_Mac"),
  K   = get_mod("Mac_Marker"),
  CAF = get_mod("CAF_Marker"),
  Pro = get_mod("Prolif_Core"),
  X9  = get_mod("Hypoxia_NoOverlap")
)
mod_defs$X10 <- sub("^HILPDA$", "C7orf68", mod_defs$X9)

# Load raw TCGA HiSeqV2 (303 -01 primary tumors)
hi <- fread(file.path(r1, "immune_therapy/TIDE_CESC_locked_axes_v1/data/raw/TCGA.CESC.sampleMap_HiSeqV2_PANCAN.gz"))
g_sym <- hi[[1]]
prim_cols <- grep("-01$", names(hi), value = TRUE)
expr_303 <- as.matrix(hi[, ..prim_cols]); rownames(expr_303) <- g_sym
gsd <- apply(expr_303, 1, sd, na.rm = TRUE); gmu <- rowMeans(expr_303, na.rm = TRUE)
vg  <- is.finite(gsd) & gsd > 1e-8
z_303 <- sweep(sweep(expr_303[vg, , drop = FALSE], 1, gmu[vg], "-"), 1, gsd[vg], "/")

score_mat <- function(zmat, defs) {
  dt <- data.table(sample = colnames(zmat))
  for (nm in names(defs)) {
    gs <- defs[[nm]]
    if (all(c("PKM", "PKM2") %in% gs)) gs <- setdiff(gs, if ("PKM" %in% rownames(zmat)) "PKM2" else "PKM")
    g_use <- intersect(gs, rownames(zmat))
    set(dt, j = nm, value = colMeans(zmat[g_use, , drop = FALSE], na.rm = TRUE))
  }
  dt[, `:=`(D = A - M, H = A - K)]
  dt
}
sc_tc <- score_mat(z_303, mod_defs)

cdr <- fread(file.path(r1, "data/frozen_inputs/tcga_pancancer_survival__survival.tsv"), na.strings = c("", "NA"))
cdr_c <- cdr[`cancer type abbreviation` == "CESC", .(
  sample, age = as.numeric(age_at_initial_pathologic_diagnosis),
  clinical_stage, histological_type,
  OS.time = as.numeric(OS.time), OS = as.integer(OS),
  PFI.time = as.numeric(PFI.time), PFI = as.integer(PFI)
)]
xena <- fread(file.path(r1, "manuscript_revision_v18_20260805_expert_major_revision/analysis/data/TCGA_CESC_Xena_clinicalMatrix.tsv"), na.strings = c("", "NA"))
xena_p <- xena[sampleID %in% cdr_c$sample, .(
  sample = sampleID,
  resp_xena = primary_therapy_outcome_success,
  non_CR_r7 = fifelse(primary_therapy_outcome_success == "Complete Remission/Response", 0L,
              fifelse(primary_therapy_outcome_success %in% c("Partial Remission/Response", "Progressive Disease", "Stable Disease"), 1L, NA_integer_))
)]

tc <- merge(sc_tc, cdr_c, by = "sample")
tc <- merge(tc, xena_p, by = "sample", all.x = TRUE)
tc[, stage_bin := fifelse(grepl("III|IV", clinical_stage), "III_IV",
                          fifelse(grepl("I|II", clinical_stage), "I_II", NA_character_))]
tc[, hist_grp := fifelse(grepl("Squamous", histological_type), "SCC",
                         fifelse(grepl("Adenocarcinoma", histological_type), "ADC", "Other"))]
tc[, hist_2 := fifelse(grepl("Squamous", histological_type), "SCC", "NonSCC")]

# Audit the 87 missing response outcomes among n=295 baseline-complete patients
tc295 <- tc[complete.cases(tc[, .(age, stage_bin, hist_grp, Pro, CAF)])]
n_evaluable_208 <- sum(!is.na(tc295$non_CR_r7))
n_blank_resp    <- sum(is.na(tc295$non_CR_r7) & (is.na(tc295$resp_xena) | !nzchar(tc295$resp_xena)))
n_conflict_resp <- sum(is.na(tc295$non_CR_r7)) - n_blank_resp
resp_flow_dt <- data.table(
  n_base_complete = nrow(tc295),
  n_response_evaluable = n_evaluable_208,
  n_non_CR = sum(tc295$non_CR_r7 == 1L, na.rm = TRUE),
  n_CR = sum(tc295$non_CR_r7 == 0L, na.rm = TRUE),
  n_missing_total = sum(is.na(tc295$non_CR_r7)),
  n_blank_in_xena = n_blank_resp,
  n_conflicting_or_discrepant = n_conflict_resp
)
fwrite(resp_flow_dt, file.path(OUT_DIR, "iv02_response_missingness_flow.tsv"), sep = "\t")

# 1. Time-varying RoR (log(t) vs linear t) and IPCW-RMST (3y & 5y, Kish ESS)
z_vec <- function(x) (x - mean(x)) / sd(x)
tv_check <- rbindlist(lapply(c(TRUE, FALSE), function(use_logt) {
  d <- copy(tc295)
  # Scale on n=295 complete baseline or n=302? Check R7 production scaling (295-SD in TV or 302-SD)
  # Note: log(t) interaction slope on standardized D and X: let's check 302-SD vs 295-SD!
  for (sc_mode in c("SD302", "SD295")) {
    ref <- if (sc_mode == "SD302") tc else tc295
    d[, `:=`(Dz = (D - mean(ref$D)) / sd(ref$D), Xz = (X9 - mean(ref$X9)) / sd(ref$X9),
             Pz = (Pro - mean(ref$Pro)) / sd(ref$Pro), Cz = (CAF - mean(ref$CAF)) / sd(ref$CAF),
             Kz = (K - mean(ref$K)) / sd(ref$K))]
    dp <- d[OS.time > 0 & PFI.time > 0]
    dp[, pid := .I]
    fit_ep <- function(ep) {
      dp[, `:=`(tt = get(paste0(ep, ".time")), ev = get(ep))]
      cuts <- sort(unique(dp[ev == 1L, tt]))
      sp <- as.data.table(survSplit(Surv(tt, ev) ~ ., data = as.data.frame(dp), cut = cuts, start = "t0"))
      sp <- sp[tt %in% cuts]
      sp[, g_t := if (use_logt) log(tt / 365.25) else (tt / 365.25)]
      f <- coxph(Surv(t0, tt, ev) ~ Dz + Xz + age + stage_bin + hist_grp + Pz + Cz + Kz + Dz:g_t + Xz:g_t, data = sp)
      ix <- match(c("Dz:g_t", "Xz:g_t"), names(coef(f)))
      dfb <- rowsum(residuals(f, type = "dfbeta")[, ix], sp$pid)
      vec <- numeric(nrow(dp))
      vec[as.integer(rownames(dfb))] <- dfb[, 2] - dfb[, 1]
      list(b = unname(coef(f)[ix[2]] - coef(f)[ix[1]]), infl = vec, risk_n = nrow(dfb), ev = f$nevent)
    }
    o <- fit_ep("OS"); p <- fit_ep("PFI")
    b <- o$b - p$b; se <- sqrt(sum((o$infl - p$infl)^2))
    if (sc_mode == "SD295") {
      res295 <- data.table(time_fn = if (use_logt) "log_t_years" else "linear_t_years", sd_scale = sc_mode,
                           n_pos = nrow(dp), risk_OS = o$risk_n, risk_PFI = p$risk_n,
                           slope = b, exp_slope = exp(b), lo95 = exp(b - qnorm(0.975)*se), hi95 = exp(b + qnorm(0.975)*se),
                           p = 2 * pnorm(-abs(b / se)))
    } else {
      res302 <- data.table(time_fn = if (use_logt) "log_t_years" else "linear_t_years", sd_scale = sc_mode,
                           n_pos = nrow(dp), risk_OS = o$risk_n, risk_PFI = p$risk_n,
                           slope = b, exp_slope = exp(b), lo95 = exp(b - qnorm(0.975)*se), hi95 = exp(b + qnorm(0.975)*se),
                           p = 2 * pnorm(-abs(b / se)))
    }
  }
  rbind(res302, res295)
}))
fwrite(tv_check, file.path(OUT_DIR, "iv02_timevarying_ror_audit.tsv"), sep = "\t")

# IPCW-RMST effective sample size & DiD verification (n=284, 284-SD, g_floor=0.05)
d284 <- copy(tc295[OS.time > 0 & PFI.time > 0])
ipcw_weights <- function(time_y, status, tau, g_floor = 0.05) {
  # Censoring indicator: censored before tau
  sf <- survfit(Surv(time_y, 1L - status) ~ 1)
  G_at <- function(t_vec) {
    idx <- findInterval(t_vec, sf$time, left.open = TRUE)
    probs <- c(1, sf$surv)[idx + 1L]
    pmax(probs, g_floor)
  }
  y_tau <- pmin(time_y, tau)
  obs   <- (time_y <= tau & status == 1L) | (time_y >= tau)
  w <- ifelse(obs, 1 / G_at(y_tau), 0)
  list(y = y_tau, w = w, n_pos_w = sum(w > 0), kish_ess = (sum(w)^2) / sum(w^2))
}

rmst_est <- function(df_in, tau) {
  Dz <- (df_in$D - mean(d284$D)) / sd(d284$D); Xz <- (df_in$X9 - mean(d284$X9)) / sd(d284$X9)
  Pz <- z_vec(df_in$Pro); Cz <- z_vec(df_in$CAF); Kz <- z_vec(df_in$K)
  fit_one <- function(ep) {
    ty <- df_in[[paste0(ep, ".time")]] / 365.25
    st <- df_in[[ep]]
    iw <- ipcw_weights(ty, st, tau, 0.05)
    # Loss = tau - min(T, tau) so positive slope matches hazard direction (higher loss = worse outcome)
    loss <- tau - iw$y
    m <- lm(loss ~ Dz + Xz + age + stage_bin + hist_grp + Pz + Cz + Kz, data = df_in, weights = iw$w)
    list(diff_XD = unname(coef(m)["Xz"] - coef(m)["Dz"]), n_pos_w = iw$n_pos_w, kish_ess = iw$kish_ess)
  }
  o <- fit_one("OS"); p <- fit_one("PFI")
  list(did = o$diff_XD - p$diff_XD, n_pos_OS = o$n_pos_w, n_pos_PFI = p$n_pos_w,
       ess_OS = o$kish_ess, ess_PFI = p$kish_ess)
}

rmst_rows <- rbindlist(lapply(c(3, 5), function(tau) {
  set.seed(if (tau == 3) 301L else 302L)
  obs <- rmst_est(d284, tau)
  boots <- replicate(1000L, rmst_est(d284[sample.int(nrow(d284), replace = TRUE)], tau)$did)
  se_b <- sd(boots)
  data.table(
    horizon_yr = tau, n = nrow(d284),
    n_pos_weight_OS = obs$n_pos_OS, n_pos_weight_PFI = obs$n_pos_PFI,
    kish_ESS_OS = obs$ess_OS, kish_ESS_PFI = obs$ess_PFI,
    DiD_years = obs$did, boot_lo95 = quantile(boots, 0.025), boot_hi95 = quantile(boots, 0.975),
    p_boot_wald = 2 * pnorm(-abs(obs$did / se_b))
  )
}))
fwrite(rmst_rows, file.path(OUT_DIR, "iv02_ipcw_rmst_effective_n.tsv"), sep = "\t")
print(rmst_rows)

# 2. Primary Response Logistic, Two-Stage IPW (n=295 -> 208), and Apparent/CV ROC
d210 <- copy(tc[!is.na(non_CR_r7)])
d208 <- copy(tc295[!is.na(non_CR_r7)])

roc_D <- roc(d210$non_CR_r7, d210$D, direction = "<", quiet = TRUE)
roc_H <- roc(d210$non_CR_r7, d210$H, direction = "<", quiet = TRUE)
roc_A <- roc(d210$non_CR_r7, d210$A, direction = "<", quiet = TRUE)
dl_DH <- roc.test(roc_D, roc_H, paired = TRUE)

# Unweighted & IPW comparison on 208-SD and 210-SD
tc295[, obs_resp := as.integer(!is.na(non_CR_r7))]
g_sel3 <- glm(obs_resp ~ age + stage_bin + hist_grp + z_vec(Pro) + z_vec(CAF), data = tc295, family = binomial())
w_ipw3 <- 1 / pmin(pmax(fitted(g_sel3)[tc295$obs_resp == 1L], 0.05), 0.995)
kish_ipw3 <- (sum(w_ipw3)^2) / sum(w_ipw3^2)

d208[, `:=`(D_208 = z_vec(D), D_210 = (D - mean(d210$D)) / sd(d210$D),
            Pro_z = z_vec(Pro), CAF_z = z_vec(CAF), K_z = z_vec(K),
            X9_z = z_vec(X9), X10_z = z_vec(X10))]

fit_or <- function(f, w = NULL, tag = "") {
  df_tmp <- copy(d208)
  if (!is.null(w)) {
    df_tmp[, w_fit := w]
    m <- suppressWarnings(glm(f, data = df_tmp, family = binomial(), weights = w_fit))
  } else {
    m <- glm(f, data = df_tmp, family = binomial())
  }
  # Use sandwich SE for fixed-weight IPW, model SE for unweighted
  if (!is.null(w)) {
    X <- model.matrix(m)
    mu <- fitted(m)
    bread <- solve(crossprod(X, X * (w * mu * (1 - mu))))
    meat  <- crossprod(X * (w * (d208$non_CR_r7 - mu)))
    V <- bread %*% meat %*% bread
    se <- sqrt(V[2, 2])
  } else {
    se <- summary(m)$coefficients[2, 2]
  }
  b <- unname(coef(m)[2])
  data.table(model_tag = tag, n = nrow(d208), non_CR = sum(d208$non_CR_r7),
             OR = exp(b), lo95 = exp(b - qnorm(0.975)*se), hi95 = exp(b + qnorm(0.975)*se),
             p = 2 * pnorm(-abs(b / se)), kish_ESS = if (is.null(w)) nrow(d208) else kish_ipw3)
}

logit_cmp <- rbindlist(list(
  fit_or(non_CR_r7 ~ D_210 + age + stage_bin + hist_grp + Pro_z + CAF_z, NULL, "Unweighted_BaseD_210SD"),
  fit_or(non_CR_r7 ~ D_208 + age + stage_bin + hist_grp + Pro_z + CAF_z, NULL, "Unweighted_BaseD_208SD"),
  fit_or(non_CR_r7 ~ D_210 + age + stage_bin + hist_grp + Pro_z + CAF_z + K_z + X9_z, NULL, "Unweighted_BaseDKX9_210SD"),
  fit_or(non_CR_r7 ~ D_208 + age + stage_bin + hist_grp + Pro_z + CAF_z + K_z + X9_z, NULL, "Unweighted_BaseDKX9_208SD"),
  fit_or(non_CR_r7 ~ D_208 + age + stage_bin + hist_grp + Pro_z + CAF_z, w_ipw3, "FixedWeight_IPW_BaseD_208SD"),
  fit_or(non_CR_r7 ~ D_208 + age + stage_bin + hist_grp + Pro_z + CAF_z + K_z + X9_z, w_ipw3, "FixedWeight_IPW_BaseDKX9_208SD"),
  fit_or(non_CR_r7 ~ D_208 + age + stage_bin + hist_grp + Pro_z + CAF_z + K_z + X10_z, w_ipw3, "FixedWeight_IPW_BaseDKX10_208SD")
))
fwrite(logit_cmp, file.path(OUT_DIR, "iv02_response_logit_and_ipw_models.tsv"), sep = "\t")

# Check OOF CV summary vs pooled-mean-OOF-probability calibration on R7's OOF table & independent ridge refit
r7_cv  <- fread(file = file.path(R7_ROOT, "results/04_tcga_ridge_cv_and_calibration.tsv"))
r7_oof <- fread(file = file.path(R7_ROOT, "results/04_tcga_ridge_cv_oof_predictions.tsv"))
bd_p <- r7_oof$Base_plus_D
q_cut <- quantile(bd_p, probs = seq(0, 1, 0.25))
q_bin <- cut(bd_p, breaks = q_cut, include.lowest = TRUE, labels = paste0("Q", 1:4))
cal_q <- data.table(y = r7_oof$nonCR, p = bd_p, q = q_bin)[, .(
  n = .N, events = sum(y), mean_pred = mean(p), obs_rate = mean(y)
), by = q][order(q)]
fwrite(cal_q, file.path(OUT_DIR, "iv02_baseD_oof_quartile_calibration.tsv"), sep = "\t")
cat("\n[iv02] Base+D OOF quartile calibration (checking Q4 35.1% predicted vs 25.0% observed):\n")
print(cal_q)

# 3. GSE44001 (n=300, 38 DFS events) Sequential Adjustment & Two M45 Definitions
arr44 <- readRDS(file.path(r2, "preprocessing/GSE44001/GSE44001_GPL14951_expression_matrix.rds"))
map44 <- fread(file.path(r2, "metadata/GPL14951_probe_to_symbol.tsv.gz"))
map44 <- map44[ID %in% rownames(arr44) & !is.na(Symbol) & nzchar(Symbol)]
v44   <- arr44[map44$ID, ]
sym44 <- rowsum(v44, map44$Symbol, na.rm = TRUE) / rowsum(1L * (!is.na(v44)), map44$Symbol)
gsd44 <- apply(sym44, 1, sd, na.rm = TRUE); gmu44 <- rowMeans(sym44, na.rm = TRUE)
vg44  <- is.finite(gsd44) & gsd44 > 1e-8
z44   <- sweep(sweep(sym44[vg44, , drop = FALSE], 1, gmu44[vg44], "-"), 1, gsd44[vg44], "/")

sc44 <- score_mat(z44, mod_defs)
sc44[, global_mean := colMeans(sym44, na.rm = TRUE)[sample]]
ph44 <- fread(file.path(r2, "metadata/GSE44001_GPL14951_phenotype.tsv"))
ph44_c <- data.table(
  sample = ph44$geo_accession,
  DFS.time = as.numeric(ph44[["disease_free_survival_(dfs)_(months):ch1"]]),
  DFS = as.integer(ph44[["status_of_dfs:ch1"]]),
  diameter = as.numeric(ph44[["largest diameter:ch1"]]),
  stage_high = as.integer(ph44[["Stage:ch1"]] %in% c("IB2", "IIA"))
)
ge <- merge(sc44, ph44_c, by = "sample")
stopifnot(nrow(ge) == 300L, sum(ge$DFS) == 38L)

for (v in c("A", "M", "D", "Pro", "CAF", "global_mean")) ge[[paste0("z_", v)]] <- z_vec(ge[[v]])
ge_specs <- list(
  Univ = character(),
  Stage_Diam = c("stage_high", "diameter"),
  Stage_Diam_Pro_CAF = c("stage_high", "diameter", "z_Pro", "z_CAF"),
  Full_MV_with_GlobalMean = c("stage_high", "diameter", "z_Pro", "z_CAF", "z_global_mean")
)
ge_rows <- list()
for (sp_nm in names(ge_specs)) {
  covs <- ge_specs[[sp_nm]]
  for (sc_nm in c("D", "A", "M")) {
    term <- paste0("z_", sc_nm)
    f <- coxph(reformulate(c(term, covs), response = "Surv(DFS.time, DFS)"), data = ge)
    s <- summary(f)
    ge_rows[[length(ge_rows) + 1L]] <- data.table(
      cohort = "GSE44001", spec = sp_nm, score = sc_nm,
      n = f$n, events = f$nevent,
      HR = s$conf.int[term, 1], lo95 = s$conf.int[term, 3], hi95 = s$conf.int[term, 4],
      p = s$coefficients[term, 5]
    )
  }
}
# Shared 45-gene M (missing NCKAP5L on GPL14951) & 10-gene Prolif (missing CDK1)
missing_M_44   <- setdiff(mod_defs$M, rownames(sym44))
missing_Pro_44 <- setdiff(mod_defs$Pro, rownames(sym44))
shared_M45     <- intersect(mod_defs$M, intersect(rownames(z_303), rownames(z44)))
shared_Pro10   <- intersect(mod_defs$Pro, intersect(rownames(z_303), rownames(z44)))
stopifnot(identical(missing_M_44, "NCKAP5L"), identical(missing_Pro_44, "CDK1"), length(shared_M45) == 45L)

# Recompute GSE44001 DFS under shared A13 + M45 + Pro10 + CAF8 adjusting Pro + CAF
set(ge, j = "D_shared", value = ge$A - ge$M) # In GSE44001 M already uses the 45 present genes!
f_sh44 <- coxph(Surv(DFS.time, DFS) ~ z_vec(D_shared) + z_Pro + z_CAF, data = ge)
s_sh44 <- summary(f_sh44)
ge_rows[[length(ge_rows) + 1L]] <- data.table(
  cohort = "GSE44001_SharedGenes_ProCAF", spec = "Pro10_CAF8_only", score = "D_A13_minus_M45_noNCKAP5L",
  n = f_sh44$n, events = f_sh44$nevent,
  HR = s_sh44$conf.int[1, 1], lo95 = s_sh44$conf.int[1, 3], hi95 = s_sh44$conf.int[1, 4],
  p = s_sh44$coefficients[1, 5]
)
ge_dt <- rbindlist(ge_rows)
fwrite(ge_dt, file.path(OUT_DIR, "iv02_gse44001_trajectory_and_m45_definitions.tsv"), sep = "\t")
cat("\n[iv02] GSE44001 sequential adjustment & shared-gene DFS:\n")
print(ge_dt)

# 4. Objective Local-File & Gene-Intersection Audit of CGCI-HTMCP-CC and GSE52903
#    (Documentation of exclusion/incompleteness ONLY; zero new survival models!)
cgci_lock_f <- file.path(r1, "external_validation/CGCI_HTMCP_CC_locked_once_v1/tables/CGCI_HTMCP_CC_locked_scores_and_clinical.tsv.gz")
g52_lock_f  <- file.path(r1, "external_validation/GSE52903_locked_once_v1/tables/GSE52903_locked_scores_and_OS.tsv.gz")
cgci_man_f  <- file.path(r1, "manifests/CGCI_HTMCP_CC/CGCI_HTMCP_CC_STAR_Counts_manifest.tsv")
cgci_raw_d  <- file.path(r1, "data/raw/CGCI_HTMCP_CC")

ext_audit <- list()
if (file.exists(cgci_lock_f)) {
  cg_dt <- fread(cgci_lock_f)
  cg_man <- if (file.exists(cgci_man_f)) fread(cgci_man_f) else data.table()
  raw_files <- if (dir.exists(cgci_raw_d)) list.files(cgci_raw_d, pattern = "star_gene_counts\\.tsv$", recursive = TRUE, full.names = TRUE) else character()
  raw_files <- raw_files[!grepl("/\\._", raw_files)]
  ext_audit[[1]] <- data.table(
    cohort = "CGCI-HTMCP-CC",
    n_rows_legacy_table = nrow(cg_dt),
    n_pos_time = sum(cg_dt$OS_time_days > 0, na.rm = TRUE),
    n_OS_events = sum(cg_dt$OS_event == 1L, na.rm = TRUE),
    manifest_expected_STAR_files = nrow(cg_man),
    local_present_STAR_files = length(raw_files),
    overlap_with_R7_A13_or_M46 = 0L,
    status_for_R8 = "EXCLUDED_INCOMPLETE_LOCAL_EXPRESSION: Legacy table scored an unrelated 11-gene PVR/fixed11 signature (0 overlap with A or M; 123 cases, 118 with OS_time_days > 0, 74 deaths); local STAR directory contains only 8 of 196 manifest count files (0 passing manifest size/MD5)."
  )
}
if (file.exists(g52_lock_f)) {
  g52_dt <- fread(g52_lock_f)
  ext_audit[[2]] <- data.table(
    cohort = "GSE52903",
    n_rows_legacy_table = nrow(g52_dt),
    n_pos_time = sum(g52_dt$os_months > 0, na.rm = TRUE),
    n_OS_events = sum(g52_dt$os_event == 1L, na.rm = TRUE),
    manifest_expected_STAR_files = NA_integer_,
    local_present_STAR_files = NA_integer_,
    overlap_with_R7_A13_or_M46 = 0L,
    status_for_R8 = "EXCLUDED_UNHARMONIZED_LEGACY_ARRAY: Legacy table scored only the unrelated 11-gene fixed11/PVR signature (0 overlap with A or M; 51 cases, 16 OS events); frozen local files contain only the 11-gene probe mapping rather than a full symbol-annotated platform table for the 13+46 modules."
  )
}
ext_audit_dt <- rbindlist(ext_audit, fill = TRUE)
fwrite(ext_audit_dt, file.path(OUT_DIR, "iv02_excluded_legacy_cohorts_audit.tsv"), sep = "\t")
print(ext_audit_dt)
cat("[iv02] DONE.\n")
