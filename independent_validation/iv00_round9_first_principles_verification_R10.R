#!/usr/bin/env Rscript
# Reconstruct factorial contrasts, sample counts and censoring weights.
# Compare the left-limit lookup with the historical indexing error.

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(survival)
  library(pROC)
})

auto_proj <- tryCatch({
  fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(fa)) dirname(dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", fa[1])), mustWork = FALSE))) else getwd()
}, error = function(e) getwd())
args <- commandArgs(trailingOnly = TRUE)
dl_root <- if (length(args) >= 1L) args[1L] else Sys.getenv("MTOR_DATA_ROOT")
r9_root <- if (length(args) >= 3L) args[3L] else Sys.getenv("MTOR_R9_DIR", unset = auto_proj)
r8_root <- if (length(args) >= 2L) args[2L] else Sys.getenv("MTOR_R8_DIR", unset = r9_root)
stopifnot(dir.exists(dl_root), dir.exists(r8_root), dir.exists(r9_root))

out_dir <- file.path(r9_root, "independent_validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("======================================================================\n")
cat("[R9 IV00] First-Principles Verification from Frozen Upstream Data\n")
cat("======================================================================\n")

# ------------------------------------------------------------------------------
# 1. BMDM 2x2 Factorial Welch vs df=8 vs 924 Residual Allocations & 20 Torin-1
# ------------------------------------------------------------------------------
cnt_dt <- fread(file.path(dl_root, "GSE235046/GSE235046_Count_table.txt.gz"))
des_dt <- fread(file.path(dl_root, "GSE235046/seed_signature/GSE235046_sample_design.csv"))
samps <- des_dt$sample
dt_mm <- cnt_dt[nzchar(geneSymbol), lapply(.SD, sum), by = .(mouse_symbol = geneSymbol), .SDcols = samps]
mat_cnt <- as.matrix(dt_mm[, -1, with = FALSE])
rownames(mat_cnt) <- dt_mm$mouse_symbol
libs <- colSums(mat_cnt)
expr_mm <- log2(sweep(mat_cnt, 2, libs, "/") * 1e6 + 1)

cu_map <- fread(file.path(dl_root, "cesc_specific_candidate_reboot_2026-07-28/tables/GSE235046_CESC_perturbation_candidate_universe.tsv.gz"))
orth_ev <- fread(file.path(dl_root, "stad_sc_reboot_2026-07-27/candidate_discovery_v1/patient_level_lineage_screen/GSE235046_human_ortholog_evidence.tsv.gz"))
map_h2m <- cu_map[nzchar(human_symbol) & nzchar(mouse_symbol), .(human_symbol, mouse_symbol)][!duplicated(human_symbol)]
m2h_orth <- unique(orth_ev[nzchar(human_symbol) & nzchar(mouse_symbol), .(human_symbol, mouse_symbol)])[!duplicated(human_symbol)]
ov_mm <- c(ITGAM = "Itgam", PKM2 = "Pkm")

fmod <- fread(file.path(r8_root, "results/01_frozen_gene_modules.tsv"))
get_mm_score <- function(mod_name, drop_mouse = character()) {
  hvec <- unique(fmod[module == mod_name, human_symbol])
  if ("PKM" %in% hvec && "PKM2" %in% hvec) hvec <- setdiff(hvec, "PKM2")
  m1 <- map_h2m[match(hvec, human_symbol), mouse_symbol]
  miss <- is.na(m1)
  if (any(miss)) m1[miss] <- m2h_orth[match(hvec[miss], human_symbol), mouse_symbol]
  hit <- hvec %in% names(ov_mm)
  if (any(hit)) m1[hit] <- ov_mm[hvec[hit]]
  g <- setdiff(unique(intersect(m1[!is.na(m1)], rownames(expr_mm))), drop_mouse)
  stopifnot(length(g) >= 2L)
  colMeans(expr_mm[g, , drop = FALSE])
}

bmdm_check <- rbindlist(lapply(list(
  list(id = "Mac_Marker", drop = character()),
  list(id = "Mtx_Mac", drop = character()),
  list(id = "Mtx_Epi", drop = character()),
  list(id = "mTORC1_MetabCore", drop = character()),
  list(id = "mTORC2_Core", drop = character()),
  list(id = "mTORC2_Core_noSgk1", mod = "mTORC2_Core", drop = "Sgk1")
), function(item) {
  mname <- if (!is.null(item$mod)) item$mod else item$id
  sc <- get_mm_score(mname, item$drop)
  d <- copy(des_dt)[, y := sc[sample]]
  d4 <- d[condition %in% c("Media", "LPS", "CS", "LPS_CS")]
  d4[, `:=`(LPS = as.integer(condition %in% c("LPS", "LPS_CS")),
            CS  = as.integer(condition %in% c("CS", "LPS_CS")))]
  # Group means & variances (n=3 each)
  st <- d4[, .(mu = mean(y), v = var(y), n = .N), by = condition]
  setkey(st, condition)
  est <- (st["LPS_CS"]$mu - st["CS"]$mu) - (st["LPS"]$mu - st["Media"]$mu)
  # Welch SE & Welch-Satterthwaite df for (+1, -1, -1, +1) contrast across 4 independent n=3 groups
  vi <- st$v / st$n
  se_w <- sqrt(sum(vi))
  df_w <- (sum(vi)^2) / sum((vi^2) / (st$n - 1L))
  ci_w <- est + c(-1, 1) * qt(0.975, df_w) * se_w
  p_w <- 2 * pt(-abs(est / se_w), df_w)
  # Pooled OLS df=8
  fit8 <- lm(y ~ LPS * CS, data = d4)
  s8 <- coef(summary(fit8))["LPS:CS", ]
  ci8 <- confint(fit8)["LPS:CS", ]
  # Exact C(12,6) = 924 balanced allocations of additive residuals
  res_add <- resid(lm(y ~ LPS + CS, data = d4))
  sgn <- ifelse(d4$LPS == d4$CS, 1, -1)
  obs_c <- sum(sgn * res_add) / 3 # equals est!
  combs6 <- combn(12L, 6L)
  perm_c <- apply(combs6, 2L, function(idx) {
    s <- rep(-1, 12L); s[idx] <- 1
    sum(s * res_add) / 3
  })
  hits_924 <- sum(abs(perm_c) >= abs(obs_c) - 1e-12)
  # Torin-1 vs LPS_CS exact C(6,3)=20
  dtor <- d[condition %in% c("LPS_CS", "LPS_CS_Torin")]
  obs_tor <- mean(dtor[condition == "LPS_CS_Torin"]$y) - mean(dtor[condition == "LPS_CS"]$y)
  c20 <- combn(6L, 3L)
  tor_p20 <- mean(apply(c20, 2L, function(idx) {
    abs(mean(dtor$y[idx]) - mean(dtor$y[-idx])) >= abs(obs_tor) - 1e-12
  }))
  data.table(
    module = item$id, beta_int = est,
    welch_se = se_w, welch_df = df_w, welch_ci_low = ci_w[1], welch_ci_high = ci_w[2], welch_p = p_w,
    ols_df8_ci_low = ci8[1], ols_df8_ci_high = ci8[2], ols_df8_p = s8[4],
    resid_hits_924 = hits_924, resid_perm_p = hits_924 / 924,
    torin_minus_dual = obs_tor, torin_perm20_p = tor_p20
  )
}))
fwrite(bmdm_check, file.path(out_dir, "r9_check_01_bmdm_welch_and_perm.tsv"), sep = "\t")
cat("\n[1] BMDM 2x2 Welch vs OLS df=8 vs 924 Residual Allocations:\n")
print(bmdm_check)

# ------------------------------------------------------------------------------
# 2. Candidate Universe Fractions (A+B vs A+B+C) & Historical Up54 / NonISR40
# ------------------------------------------------------------------------------
cand_u <- fread(file.path(dl_root, "cesc_specific_candidate_reboot_2026-07-28/tables/GSE235046_CESC_perturbation_candidate_universe.tsv.gz"))
cat("\n[2a] Candidate universe columns:\n")
print(names(cand_u))
hm <- cand_u[human_mapped == TRUE & nzchar(human_symbol)]
# Identify bidirectional conflict human symbol (ZNF850)
dir_cnt <- hm[, .(n_dir = uniqueN(perturbation_direction)), by = human_symbol]
conflict_syms <- dir_cnt[n_dir > 1L, human_symbol]
cat("Direction-conflicting human symbols:", paste(conflict_syms, collapse = ", "), "\n")
hm_clean <- unique(hm[!human_symbol %in% conflict_syms], by = c("human_symbol", "perturbation_direction"))
hm_clean[, is_AB := tier_rank %in% c(1L, 2L)]
cand_frac <- hm_clean[, .(
  n_ABC = .N,
  n_AB = sum(is_AB),
  pct_AB_of_ABC = 100 * sum(is_AB) / .N
), by = perturbation_direction]
fwrite(cand_frac, file.path(out_dir, "r9_check_02_candidate_tier_fractions.tsv"), sep = "\t")
print(cand_frac)

# Historical Hallmark mTORC1_SIGNALING overrepresentation (11,894 background, 193 Hallmark genes)
leg_ora <- fread(file.path(dl_root, "mitoxyperilysis_core_rebuild_2026-07-26/tables/GSE235046_core_pathway_overrepresentation.tsv.gz"))
leg_sets <- fread(file.path(dl_root, "mitoxyperilysis_core_rebuild_2026-07-26/tables/mitoxyperilysis_core_gene_sets_long.tsv"))
cat("\n[2b] Legacy frozen overrepresentation rows for HALLMARK_MTORC1_SIGNALING:\n")
print(leg_ora[gene_set == "HALLMARK_MTORC1_SIGNALING", .(signature, universe_n, candidate_n, set_n, overlap_n, pvalue, fdr)])
cat("Legacy set sizes in mitoxyperilysis_core_gene_sets_long.tsv:\n")
print(leg_sets[, .N, by = set_name])

# Reconstruct exact hypergeometric P for Up54 (12/54) & NonISR40 (2/40) vs Up+Down 97 (12/97) & NonISR 83 (2/83)
mtor_overlap_up <- strsplit(leg_ora[signature == "strict_core_full" & gene_set == "HALLMARK_MTORC1_SIGNALING", overlap_genes], ",")[[1]]
up54_genes <- unique(fmod[module == "Mtx_Strict_Up54", human_symbol])
nonisr40_genes <- unique(fmod[module == "Mtx_Strict_NonISR", human_symbol])
k_up54 <- length(intersect(up54_genes, mtor_overlap_up))
k_nonisr40 <- length(intersect(nonisr40_genes, mtor_overlap_up))
hallmark_audit <- data.table(
  subset_label = c("Up54_Induced_Only", "NonISR40_Induced_Only", "Legacy97_UpPlusDown", "Legacy83_NonISR_UpPlusDown"),
  universe_N = 11894L,
  hallmark_K = 193L,
  sample_n = c(length(up54_genes), length(nonisr40_genes), 97L, 83L),
  overlap_k = c(k_up54, k_nonisr40, 12L, 2L),
  hyper_p_onesided = c(
    phyper(k_up54 - 1L, 193L, 11894L - 193L, length(up54_genes), lower.tail = FALSE),
    phyper(k_nonisr40 - 1L, 193L, 11894L - 193L, length(nonisr40_genes), lower.tail = FALSE),
    phyper(12L - 1L, 193L, 11894L - 193L, 97L, lower.tail = FALSE),
    phyper(2L - 1L, 193L, 11894L - 193L, 83L, lower.tail = FALSE)
  )
)
fwrite(hallmark_audit, file.path(out_dir, "r9_check_03_legacy_hallmark_mtorc1.tsv"), sep = "\t")
print(hallmark_audit)

# ------------------------------------------------------------------------------
# 3. Single-Cell & Longitudinal Exact Counts, Composition, & Convex Hull
# ------------------------------------------------------------------------------
umap_dt <- fread(file.path(r8_root, "results/02_gse297041_umap_cells_81420.tsv.gz"))
cat("\n[3a] GSE297041 81,420-cell UMAP 12-lineage breakdown:\n")
lin_cnt <- umap_dt[, .N, by = broad_lineage][order(-N)]
print(lin_cnt)
cat("Total UMAP cells:", sum(lin_cnt$N), "\n")

# Longitudinal 4 held-out donors equal-weight zero-padded composition (with & without neutrophils)
u_long <- umap_dt[donor_role == "HeldOut_Longitudinal4"]
donors4 <- sort(unique(u_long$patient_id))
tps3 <- c("pre_RT", "on_RT_1", "on_RT_2")
comp_grid <- CJ(patient_id = donors4, timepoint = tps3)
visit_tot <- u_long[, .(n_tot = .N,
                        n_epi = sum(broad_lineage == "epithelial_tumor_candidate"),
                        n_mye = sum(broad_lineage == "myeloid"),
                        n_neu = sum(broad_lineage == "neutrophil")),
                    by = .(patient_id, timepoint)]
comp_m <- merge(comp_grid, visit_tot, by = c("patient_id", "timepoint"), all.x = TRUE)[!is.na(n_tot)]
comp_m[, `:=`(
  pct_epi = 100 * n_epi / n_tot,
  pct_mye_excl_neu = 100 * n_mye / n_tot,
  pct_neu = 100 * n_neu / n_tot,
  pct_mye_plus_neu = 100 * (n_mye + n_neu) / n_tot
)]
comp_sum <- comp_m[, .(
  n_donors = .N,
  mean_epi = mean(pct_epi),
  mean_mye_excl_neu = mean(pct_mye_excl_neu),
  mean_neu = mean(pct_neu),
  mean_mye_plus_neu = mean(pct_mye_plus_neu)
), by = .(timepoint = factor(timepoint, levels = tps3))][order(timepoint)]
fwrite(comp_sum, file.path(out_dir, "r9_check_04_gse297041_composition_neutrophils.tsv"), sep = "\t")
cat("\n[3b] GSE297041 4-donor equal-weight composition (separating & combining neutrophils):\n")
print(comp_sum)

# 5 excluded longitudinal donors on-treatment cell counts
l12 <- fread(file.path(r8_root, "results/03_latest12_all_donors_evaluability.tsv"))
cat("\n[3c] 5 excluded longitudinal donors (nE0, nM0, nE1, nM1, dM):\n")
print(l12[eligible_ge20 == FALSE, .(cohort, donor_code, donor_id, timepoint, nE0, nM0, nE1, nM1, dM)])
cat(sprintf("Excluded 5 donors: nE1 range = %d..%d | nM1 range = %d..%d | mean dM = %+.5f\n",
            min(l12[eligible_ge20 == FALSE]$nE1), max(l12[eligible_ge20 == FALSE]$nE1),
            min(l12[eligible_ge20 == FALSE]$nM1), max(l12[eligible_ge20 == FALSE]$nM1),
            mean(l12[eligible_ge20 == FALSE]$dM)))

# Tier-3 14-cancer actual cell counts from 02_external14_3tier_donor_scores.tsv
t3d <- fread(file.path(r8_root, "results/02_external14_3tier_donor_scores.tsv"))[grepl("Tier3", tier)]
cat(sprintf("\n[3d] Tier-3 14 invasive cancers total cells: epithelial = %d, myeloid = %d\n",
            sum(t3d$n_epi), sum(t3d$n_mye)))

# GSE297038 12-pair 2D (dK, dE) convex-hull vertices
b38 <- fread(file.path(r8_root, "results/03_gse297038_paired_sample_scores.tsv"))
b38_w <- dcast(b38, case_id ~ time, value.var = c("Mac_Marker", "Epi_Marker"))
b38_w[, `:=`(dK = Mac_Marker_3weeks - Mac_Marker_preRT, dE = Epi_Marker_3weeks - Epi_Marker_preRT)]
hull_idx <- chull(b38_w$dK, b38_w$dE)
hull_cases <- b38_w$case_id[hull_idx]
cat("\n[3e] Exact 2D convex-hull vertices of (dK, dE) across 12 GSE297038 pairs:\n")
print(b38_w[hull_idx, .(case_id, dK, dE)])
fwrite(b38_w[, .(case_id, dK, dE, is_hull_vertex = case_id %in% hull_cases)],
       file.path(out_dir, "r9_check_05_gse297038_hull_vertices.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# 4. Direct Product-Limit G(y-) IPCW-RMST Counterexample & Patch Falsification
# ------------------------------------------------------------------------------
tcga <- fread(file.path(r8_root, "results/04_tcga_cesc_scores_and_clinical.tsv"), na.strings = c("", "NA"))
d295 <- tcga[!is.na(OS.time) & !is.na(OS) & !is.na(PFI.time) & !is.na(PFI) &
             !is.na(age_at_initial_pathologic_diagnosis) & !is.na(stage_bin) & !is.na(hist_grp)]
d284 <- copy(d295)[OS.time > 0 & PFI.time > 0]

# Independent direct product-limit G(y-) from first principles (NO survfit indexing!)
direct_G_left <- function(time_d, event_ind, eval_y) {
  # Censoring indicator: c_i = 1 - event_ind
  c_ind <- 1L - as.integer(event_ind)
  c_times <- sort(unique(time_d[c_ind == 1L]))
  # At jump time u, risk set size Y(u) = sum(time_d >= u)
  # Wait: in standard Kaplan-Meier survfit(Surv(time, 1 - ev) ~ 1), when an event (1-ev == 0)
  # and a censoring (1-ev == 1) tie at the exact same day u, both are in Y(u) = sum(time_d >= u)!
  Y_u <- sapply(c_times, function(u) sum(time_d >= u))
  dC_u <- sapply(c_times, function(u) sum(time_d == u & c_ind == 1L))
  factors <- 1 - dC_u / Y_u
  sapply(eval_y, function(y) {
    prior <- which(c_times < y)
    if (length(prior) == 0L) 1.0 else prod(factors[prior])
  })
}

rmst_audit_rows <- list()
for (tau_yr in c(3, 5)) {
  td <- tau_yr * 365.25
  for (ep in c("OS", "PFI")) {
    tv <- d284[[paste0(ep, ".time")]]
    ev <- d284[[ep]]
    oi <- as.integer((tv <= td & ev == 1L) | (tv >= td))
    y_eval <- ifelse(tv >= td, td, tv)

    # Method A: Direct first-principles product-limit G(y-)
    g_direct <- pmax(direct_G_left(tv, ev, y_eval), 0.05)
    w_direct <- oi / g_direct

    # Method B: Production scripts/04 implementation
    sf_d <- survfit(Surv(tv, 1L - ev) ~ 1)
    gi_prod <- findInterval(y_eval - 1e-8, sf_d$time)
    g_prod <- ifelse(gi_prod == 0L, 1.0, pmax(sf_d$surv[pmax(gi_prod, 1L)], 0.05))
    w_prod <- oi / g_prod

    # Method C: left-open interval search on the years scale
    ty <- tv / 365.25
    sf_y <- survfit(Surv(ty, 1L - ev) ~ 1)
    y_yr <- pmin(ty, tau_yr)
    idx_patch <- findInterval(y_yr, sf_y$time, left.open = TRUE)
    g_patch <- pmax(c(1, sf_y$surv)[idx_patch + 1L], 0.05)
    w_patch <- oi / g_patch

    # Method D: Buggy R8 iv02 (prepended 0 AND added +1)
    idx_bug <- findInterval(pmax(y_yr - 1e-10, 0), c(0, sf_y$time))
    g_bug <- pmax(c(1, sf_y$surv)[pmin(idx_bug + 1L, length(sf_y$surv) + 1L)], 0.05)
    w_bug <- oi / g_bug

    ess_fn <- function(w) sum(w)^2 / sum(w^2)
    rmst_audit_rows[[length(rmst_audit_rows) + 1L]] <- data.table(
      tau_years = tau_yr, endpoint = ep, n = nrow(d284),
      n_pos_weights = sum(w_direct > 0),
      max_diff_direct_vs_prod04 = max(abs(w_direct - w_prod)),
      max_diff_direct_vs_patch  = max(abs(w_direct - w_patch)),
      n_mismatched_pos_weights_in_R8_iv02 = sum(w_direct > 0 & abs(w_direct - w_bug) > 1e-10),
      ESS_direct_and_prod04 = ess_fn(w_direct),
      ESS_patch = ess_fn(w_patch),
      ESS_buggy_R8_iv02 = ess_fn(w_bug)
    )
  }
}
rmst_check <- rbindlist(rmst_audit_rows)
fwrite(rmst_check, file.path(out_dir, "r9_check_06_ipcw_rmst_G_left_counterexample.tsv"), sep = "\t")
cat("\n[4a] Direct Product-Limit G(y-) vs Prod 04 vs Patch vs Buggy R8 iv02:\n")
print(rmst_check)

# ------------------------------------------------------------------------------
# 5. Lipo8 vs Glyco5 Separate vs Joint RoR & Stage q24 Asymptotic vs Exact Perm
# ------------------------------------------------------------------------------
cat("\n[5a] Checking 04_tcga_direct_lipo8_vs_glyco5_ror.tsv & 04_tcga_same_patient_RoR_D_vs_A.tsv:\n")
print(fread(file.path(r8_root, "results/04_tcga_direct_lipo8_vs_glyco5_ror.tsv")))
print(fread(file.path(r8_root, "results/04_tcga_same_patient_RoR_D_vs_A.tsv"))[, .(comparison, left_score, right_score, direct_ratio_left_over_right, direct_CI_low, direct_CI_high, direct_p)])

stg <- fread(file.path(r8_root, "results/02_scrna_progression_trends.tsv"))
cat("\n[5b] Stage trends Epithelial A asymptotic vs exact-perm q24:\n")
print(stg[lineage == "Epithelial" & module == "mTORC1_MetabCore",
          .(cohort, n, spearman_rho, p_value, exact_tied_perm_p,
            q24_primary_OM13_family, q24_sensitivity_OM10_family, q24_exact_perm_within_family)])

cat("\n[5c] Solo57 GSE197461-only full-cohort holdout table:\n")
print(fread(file.path(r8_root, "results/01_discovery_gse197461_only_sensitivity.tsv")))

cat("\n[5d] Three-platform split-half reliability (NonISR83, Up-Down97, Mtx_Mac):\n")
print(fread(file.path(r8_root, "results/04_bulk_split_half_reliability.tsv"))[
  module %in% c("Legacy_NonISR_UpMinusDown83", "Legacy_Up54_Minus_Down43", "Mtx_Mac")
])
