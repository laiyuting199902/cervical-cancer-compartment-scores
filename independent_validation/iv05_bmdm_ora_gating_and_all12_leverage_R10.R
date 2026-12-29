#!/usr/bin/env Rscript
# Verify perturbation contrasts, enrichment denominators and leave-one-pair-out estimates.

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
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

# 1. BMDM GSE235046 Raw Counts + Exact C(12,6)=924 & C(6,3)=20 Enumerations
raw_cnt <- fread(file.path(DATA_ROOT, "GSE235046/GSE235046_Count_table.txt.gz"))
des     <- fread(file.path(DATA_ROOT, "GSE235046/seed_signature/GSE235046_sample_design.csv"))
stopifnot(nrow(raw_cnt) == 55665L, all(des$sample == names(raw_cnt)[5:19]))

m_cnt <- rowsum(as.matrix(raw_cnt[, 5:19, with = FALSE]), group = raw_cnt$geneSymbol, reorder = FALSE)
m_cnt <- m_cnt[!is.na(rownames(m_cnt)) & nzchar(rownames(m_cnt)), , drop = FALSE]
E_bmdm <- log2(1 + sweep(m_cnt, 2, colSums(m_cnt), "/") * 1e6)

cu  <- fread(file.path(r1, "tables/GSE235046_CESC_perturbation_candidate_universe.tsv.gz"))
ful <- fread(file.path(DATA_ROOT, "stad_sc_reboot_2026-07-27/candidate_discovery_v1/patient_level_lineage_screen/GSE235046_human_ortholog_evidence.tsv.gz"))

orth_links <- unique(rbindlist(list(
  data.table(human_symbol = c("PKM2", "ITGAM"), mouse_symbol = c("Pkm", "Itgam")),
  cu[nzchar(human_symbol) & nzchar(mouse_symbol), .(human_symbol, mouse_symbol)],
  ful[nzchar(human_symbol) & nzchar(mouse_symbol), .(human_symbol, mouse_symbol)]
)), by = "human_symbol")

bmdm_mods <- c("Mtx_Mac", "Mtx_Epi", "Mac_Marker", "mTORC1_MetabCore", "mTOR_Glyco5", "mTOR_Lipo8", "mTORC1_Spec", "mTORC2_Core", "Prolif_Core")
ext7 <- setdiff(bmdm_mods, c("Mtx_Mac", "Mtx_Epi"))

ord_idx <- unlist(lapply(c("Media", "LPS", "CS", "LPS_CS", "LPS_CS_Torin"), function(cc) which(des$condition == cc)))
signs_924 <- matrix(-1, 12, choose(12, 6))
c12_6 <- combn(12, 6)
for (k in seq_len(ncol(c12_6))) signs_924[c12_6[, k], k] <- 1
z_int <- rep(c(1, -1, -1, 1), each = 3)
X_add <- cbind(1, rep(c(0, 1, 0, 1), each = 3), rep(c(0, 0, 1, 1), each = 3))

bmdm_dt <- rbindlist(lapply(bmdm_mods, function(mn) {
  hg <- get_mod(mn)
  mg <- unique(intersect(orth_links[match(hg, human_symbol), mouse_symbol], rownames(E_bmdm)))
  s  <- colMeans(E_bmdm[mg, , drop = FALSE])
  y12 <- s[ord_idx[1:12]]
  arm_mat <- matrix(y12, nrow = 4, ncol = 3, byrow = TRUE)
  arm_mu  <- rowMeans(arm_mat)
  arm_var <- apply(arm_mat, 1, var)
  beta_I  <- sum(z_int * y12) / 3
  # Note: in balanced 2x2 with n=3/arm, homoskedastic residual MS = mean(arm_var), so SE(I) = sqrt(4 * mean(arm_var) / 3) = sqrt(sum(arm_var) / 3)!
  se_I    <- sqrt(sum(arm_var) / 3)
  df_welch <- 2 * (sum(arm_var)^2) / sum(arm_var^2)
  res_add <- as.numeric(y12 - X_add %*% solve(crossprod(X_add), crossprod(X_add, y12)))
  null_924 <- as.vector(crossprod(signs_924, res_add)) / 3
  hits_924 <- sum(abs(null_924) >= abs(beta_I) - 1e-10)

  y_dual <- s[ord_idx[10:12]]
  y_tor  <- s[ord_idx[13:15]]
  tt_tor <- t.test(y_tor, y_dual)
  pool6  <- c(y_tor, y_dual)
  null_20 <- apply(combn(6, 3), 2, function(ix) mean(pool6[ix]) - mean(pool6[-ix]))
  hits_20 <- sum(abs(null_20) >= abs(mean(y_tor) - mean(y_dual)) - 1e-10)

  data.table(
    module = mn, is_post_selection = !(mn %in% ext7), n_mouse_genes = length(mg),
    mean_Media = arm_mu[1], mean_LPS = arm_mu[2], mean_CS = arm_mu[3], mean_LPS_CS = arm_mu[4], mean_Torin = mean(y_tor),
    beta_interaction = beta_I,
    ci8_lo = beta_I - qt(0.975, 8) * se_I, ci8_hi = beta_I + qt(0.975, 8) * se_I, p_model_df8 = 2 * pt(-abs(beta_I / se_I), 8),
    df_welch = df_welch, ci_welch_lo = beta_I - qt(0.975, df_welch) * se_I, ci_welch_hi = beta_I + qt(0.975, df_welch) * se_I,
    p_welch = 2 * pt(-abs(beta_I / se_I), df_welch),
    resid_perm_hits_of_924 = hits_924, p_resid_perm924 = hits_924 / 924,
    torin_minus_dual = mean(y_tor) - mean(y_dual),
    torin_welch_lo = tt_tor$conf.int[1], torin_welch_hi = tt_tor$conf.int[2], torin_welch_p = tt_tor$p.value,
    torin_perm_hits_of_20 = hits_20, p_torin_perm20 = hits_20 / 20
  )
}))
bmdm_dt[is_post_selection == FALSE, `:=`(BH7_model = p.adjust(p_model_df8, "BH"), BH7_perm924 = p.adjust(p_resid_perm924, "BH"))]
fwrite(bmdm_dt, file.path(OUT_DIR, "iv05_bmdm_2x2_welch_perm924_perm20.tsv"), sep = "\t")
cat("[iv05] BMDM 2x2 interaction & permutation results:\n")
print(bmdm_dt[, .(module, round(beta_interaction, 3), signif(p_model_df8, 3), signif(p_welch, 3),
                  resid_perm_hits_of_924, round(p_resid_perm924, 5), round(torin_minus_dual, 3), round(p_torin_perm20, 2))])

# 2. Ortholog ZNF850 vs CXCL3 Swap in 553 UP, Direction-Conditioned Saturation, & Legacy 97-Core ISR Audit
fg_cand_up <- unique(cu[grepl("^[AB]_", perturbation_tier) & perturbation_direction == "induced_by_dual_reversed_by_torin" & nzchar(human_symbol), human_symbol])
# Single-table full ortholog evaluation
pass_up_mouse <- ful[
  !is.na(baseMean_dual_vs_media) & baseMean_dual_vs_media >= 25 &
  !is.na(padj_dual_vs_media) & padj_dual_vs_media <= 0.05 & log2FC_dual_vs_media > 0 &
  !is.na(padj_dual_vs_lps)   & padj_dual_vs_lps   <= 0.05 & log2FC_dual_vs_lps   >= 0.5 &
  !is.na(padj_dual_vs_cs)    & padj_dual_vs_cs    <= 0.05 & log2FC_dual_vs_cs    >= 0.5 &
  !is.na(padj_torin_vs_dual) & padj_torin_vs_dual <= 0.05 & log2FC_torin_vs_dual <= -0.5 &
  ((!is.na(padj_lps_cs_interaction) & padj_lps_cs_interaction <= 0.05 & log2FC_lps_cs_interaction > 0) |
   (log2FC_dual_vs_media >= 1.5 & log2FC_dual_vs_lps >= 1.5 & log2FC_dual_vs_cs >= 1.5 & log2FC_torin_vs_dual <= -1.5))
]
fg_full_up <- unique(pass_up_mouse[nzchar(human_symbol), human_symbol])
cat(sprintf("[iv05] 553 UP member swap check: len(cand)=%d, len(full)=%d, cand_only=%s, full_only=%s\n",
            length(fg_cand_up), length(fg_full_up),
            paste(setdiff(fg_cand_up, fg_full_up), collapse = ","),
            paste(setdiff(fg_full_up, fg_cand_up), collapse = ",")))

# Direction-conditioned interaction test within 1,257 candidate pool (excluding conflicting ZNF850)
cu_clean <- cu[nzchar(human_symbol) & human_symbol != "ZNF850"]
up_pool  <- unique(cu_clean[perturbation_direction == "induced_by_dual_reversed_by_torin", human_symbol])
dn_pool  <- unique(cu_clean[perturbation_direction != "induced_by_dual_reversed_by_torin", human_symbol])
up_ab    <- intersect(up_pool, fg_cand_up)
dn_ab    <- unique(cu_clean[grepl("^[AB]_", perturbation_tier) & perturbation_direction != "induced_by_dual_reversed_by_torin", human_symbol])
cat(sprintf("[iv05] Direction-conditioned candidate saturation: UP %d/%d (%.1f%%), DOWN %d/%d (%.1f%%)\n",
            length(up_ab), length(up_pool), 100*length(up_ab)/length(up_pool),
            length(dn_ab), length(dn_pool), 100*length(dn_ab)/length(dn_pool)))

# Legacy 97-core Hallmark mTORC1 ISR dependence check
old_ora_f <- file.path(DATA_ROOT, "mitoxyperilysis_core_rebuild_2026-07-26/tables/GSE235046_core_pathway_overrepresentation.tsv.gz")
if (file.exists(old_ora_f)) {
  old_ora <- fread(file = old_ora_f)
  mtor_rows <- old_ora[grepl("MTORC1", gene_set, ignore.case = TRUE)]
  fwrite(mtor_rows, file.path(OUT_DIR, "iv05_legacy97_hallmark_mtorc1_isr_audit.tsv"), sep = "\t")
}

# 3. Discovery Threshold Grid & Exact Resolution of 61/36 vs 61/38 vs 61/39!
g19 <- readRDS(file.path(r1, "immune_ecology/GSE197461_locked_axes_v1/preprocessing/GSE197461_patient_lineage_pseudobulk_singlet_counts.rds"))
g29 <- readRDS(file.path(r1, "preprocessing/GSE297041/GSE297041_patient_time_lineage_pseudobulk_counts.rds"))
g29$metadata[, patient_id := as.character(patient_id)]
logcpm_pb <- function(cnt) { cs <- colSums(cnt); log2(1 + sweep(as.matrix(cnt), 2, cs, "/") * 1e6) }

m19 <- g19$metadata[n_cells >= 20]
e19 <- logcpm_pb(g19$counts[, m19$pseudobulk_id])
p19 <- sort(unique(m19$patient))
my19 <- sapply(p19, function(p) m19[patient == p & lineage == "myeloid", pseudobulk_id][1])
ep19 <- sapply(p19, function(p) m19[patient == p & lineage == "epithelial", pseudobulk_id][1])
cf19 <- sapply(p19, function(p) m19[patient == p & lineage == "CAF", pseudobulk_id][1])

disc5 <- c("324", "325", "327", "330", "332")
m29 <- g29$metadata[n_cells >= 20 & timepoint == "pre_RT" & patient_id %in% disc5]
e29 <- logcpm_pb(g29$counts[, m29$pseudobulk_id])
my29 <- sapply(disc5, function(p) m29[patient_id == p & broad_lineage == "myeloid", pseudobulk_id][1])
ep29 <- sapply(disc5, function(p) m29[patient_id == p & broad_lineage == "epithelial_tumor_candidate", pseudobulk_id][1])
cf29 <- sapply(disc5, function(p) m29[patient_id == p & broad_lineage == "CAF_candidate", pseudobulk_id][1])

g538 <- sort(Reduce(intersect, list(fg_cand_up, rownames(e19), rownames(e29))))
stopifnot(length(g538) == 538L)

d_tab <- data.table(
  gene = g538,
  pos19 = rowSums(e19[g538, my19] - e19[g538, ep19] > 0),
  neg19 = rowSums(e19[g538, my19] - e19[g538, ep19] < 0),
  dm19  = rowMeans(e19[g538, my19] - e19[g538, ep19]),
  pos29 = rowSums(e29[g538, my29] - e29[g538, ep29] > 0),
  neg29 = rowSums(e29[g538, my29] - e29[g538, ep29] < 0),
  dm29  = rowMeans(e29[g538, my29] - e29[g538, ep29]),
  my_gt_caf19 = rowMeans(e19[g538, my19]) > rowMeans(e19[g538, cf19]),
  ep_gt_caf19 = rowMeans(e19[g538, ep19]) > rowMeans(e19[g538, cf19]),
  my_gt_caf29 = rowMeans(e29[g538, my29]) > rowMeans(e29[g538, cf29]),
  ep_gt_caf29 = rowMeans(e29[g538, ep29]) > rowMeans(e29[g538, cf29]),
  mu_my29 = rowMeans(e29[g538, my29]),
  mu_ep29 = rowMeans(e29[g538, ep29])
)

eval_gate <- function(n1, n2, delta_cut, floor_cut, keep_caf = TRUE, tag = "") {
  m_ok <- d_tab$pos19 >= n1 & d_tab$pos29 >= n2 & d_tab$dm19 > delta_cut & d_tab$dm29 > delta_cut & d_tab$mu_my29 > floor_cut
  e_ok <- d_tab$pos19 <= (8L - n1) & d_tab$pos29 <= (5L - n2) & d_tab$dm19 < -delta_cut & d_tab$dm29 < -delta_cut & d_tab$mu_ep29 > floor_cut
  if (keep_caf) {
    m_ok <- m_ok & d_tab$my_gt_caf19 & d_tab$my_gt_caf29
    e_ok <- e_ok & d_tab$ep_gt_caf19 & d_tab$ep_gt_caf29
  }
  data.table(scenario = tag, n1 = n1, n2 = n2, delta_cut = delta_cut, floor_cut = floor_cut, keep_caf = keep_caf,
             n_M = sum(m_ok), n_E = sum(e_ok),
             extra_E_vs_submitted = paste(setdiff(d_tab$gene[e_ok], get_mod("Mtx_Epi")), collapse = ","))
}

gate_grid <- rbindlist(list(
  eval_gate(7, 5, 1.0, 2.0, TRUE,  "Submitted_R7_46_31"),
  eval_gate(6, 4, 1.0, 2.0, TRUE,  "Relax_Donor_6of8_4of5_57_34"),
  eval_gate(7, 5, 0.5, 2.0, TRUE,  "Relax_Delta0.5_KeepCAF_KeepFloor2_61_36"),
  eval_gate(7, 5, 0.5, 1.0, TRUE,  "Relax_Delta0.5_KeepCAF_Floor1_61_38"),
  eval_gate(7, 5, 0.5, 0.0, TRUE,  "Relax_Delta0.5_KeepCAF_NoFloor_61_40"),
  eval_gate(7, 5, 0.5, 2.0, FALSE, "Relax_Delta0.5_DropCAF_KeepFloor2"),
  eval_gate(7, 5, 1.0, 1.0, TRUE,  "Relax_Floor1_Only_46_33"),
  eval_gate(7, 5, 1.5, 2.0, TRUE,  "Tight_Delta1.5"),
  eval_gate(8, 5, 1.0, 2.0, TRUE,  "Tight_Donor_8of8_5of5")
))
fwrite(gate_grid, file.path(OUT_DIR, "iv05_discovery_gating_61_36_vs_61_39_audit.tsv"), sep = "\t")
cat("\n[iv05] Discovery gating threshold audit:\n")
print(gate_grid)

# 4. GSE297038 All-12 Single-Pair Leave-One-Out Deletions, Convex Hull Check, & Comparator Counts!
f297 <- file.path(r2, "raw/GSE297038/GSE297038_17pairs_counts_merged.tsv.gz")
con <- gzfile(f297, "rt"); hdr297 <- strsplit(readLines(con, 1L), "\t")[[1]]; close(con)
cnt297 <- fread(f297, skip = 1L, header = FALSE)
ph297  <- fread(file.path(r2, "metadata/GSE297038_GPL24676_phenotype.tsv"))
annot15 <- fread(file.path(r2, "raw/GSE151666/GSE151666_cervix_institute_68_fpkm.tsv.gz"), select = 1:2)

sym297 <- annot15$gene_name[match(sub("\\..*$", "", cnt297[[1]]), sub("\\..*$", "", annot15$gene_id))]
ok_s   <- !is.na(sym297) & nzchar(sym297)
mat297 <- rowsum(as.matrix(cnt297[ok_s, -1, with = FALSE]), sym297[ok_s])
lcpm297 <- log2(1 + sweep(mat297, 2, colSums(mat297), "/") * 1e6)
colnames(lcpm297) <- make.unique(hdr297)

dup_hdr <- names(table(hdr297)[table(hdr297) > 1L])
clean_cases <- sort(unique(sub("_(preRT|3weeks)$", "", hdr297[!(hdr297 %in% dup_hdr)])))
stopifnot(length(clean_cases) == 12L)

# Build 926-gene comparator pool + NN20 & Uniform 1,000 sets (exact seed 7282 & 20261218)
hi <- fread(file.path(r1, "immune_therapy/TIDE_CESC_locked_axes_v1/data/raw/TCGA.CESC.sampleMap_HiSeqV2_PANCAN.gz"))
ex_tc <- t(as.matrix(hi[, grep("-01$", names(hi)), with = FALSE])); colnames(ex_tc) <- hi[[1]]
surv_tc <- fread(file.path(r1, "data/frozen_inputs/tcga_pancancer_survival__survival.tsv"))
pats_tc <- sort(intersect(rownames(ex_tc), surv_tc[`cancer type abbreviation` == "CESC", sample]))
zz_tc <- scale(ex_tc)[pats_tc, ]

# Baseline lineage stats on all genes for pool construction
all_g_both <- Reduce(intersect, list(rownames(e19), rownames(e29), colnames(ex_tc)))
g1_st <- cbind(avg = rowMeans(e19[all_g_both, my19]), enrich = rowMeans(e19[all_g_both, my19] - e19[all_g_both, ep19]),
               n = rowSums(e19[all_g_both, my19] - e19[all_g_both, ep19] > 0), caf = rowMeans(e19[all_g_both, my19] - e19[all_g_both, cf19]))
g2_st <- cbind(avg = rowMeans(e29[all_g_both, my29]), enrich = rowMeans(e29[all_g_both, my29] - e29[all_g_both, ep29]),
               n = rowSums(e29[all_g_both, my29] - e29[all_g_both, ep29] > 0), caf = rowMeans(e29[all_g_both, my29] - e29[all_g_both, cf29]))
sd_tc <- apply(ex_tc[, all_g_both], 2, sd)
core13_names <- c("Mtx_Mac","Mtx_Epi","mTORC1_MetabCore","mTORC1_Machinery","Mtx_Strict_Up54","Mtx_Strict_NonISR",
                  "Mtx_Strict_ISR14","Mtx_Strict_Down43","Mitophagy_Core","Mac_Marker","Epi_Marker","CAF_Marker","Prolif_Core")
excl_genes <- unique(c(unlist(lapply(core13_names, get_mod)), cu$human_symbol))
pass_pool <- (g1_st[, "n"] >= 7 & g1_st[, "caf"] > 0 & g1_st[, "enrich"] > 1) &
             (g2_st[, "n"] >= 5 & g2_st[, "caf"] > 0 & g2_st[, "enrich"] > 1 & g2_st[, "avg"] > 2) & (sd_tc > 1e-8)
pool926 <- setdiff(all_g_both[pass_pool], excl_genes)
stopifnot(length(pool926) == 926L)

targets46 <- get_mod("Mtx_Mac")
K_tc <- rowMeans(zz_tc[, intersect(get_mod("Mac_Marker"), colnames(zz_tc))])
all_pool_t <- c(pool926, targets46)
feat6 <- scale(cbind(g1_st[all_pool_t, 1:2], g2_st[all_pool_t, 1:2], sd_tc[all_pool_t],
                     cor(zz_tc[, all_pool_t], K_tc, method = "spearman")[, 1]))
ranks_nn <- apply(as.matrix(dist(feat6))[pool926, targets46], 2, order)

set.seed(7282)
nn1000 <- replicate(5000L, {
  taken <- logical(length(pool926)); pick_out <- integer(length(targets46))
  for (j in sample.int(length(targets46))) {
    cand <- ranks_nn[, j]; p <- cand[!taken[cand]][sample.int(20L, 1L)]
    pick_out[j] <- p; taken[p] <- TRUE
  }
  pick_out
})[, 1:1000]
set.seed(20261218)
unif1000 <- replicate(1000L, sample.int(length(pool926), length(targets46)))

# 2D convex hull inclusion check for origin (0,0) in (dK, dE)
origin_in_hull <- function(x, y) {
  pts <- cbind(x, y)
  ch <- chull(pts)
  poly <- pts[c(ch, ch[1]), , drop = FALSE]
  # Origin inside convex polygon iff all cross products of consecutive edges to origin have same sign (or 0)
  cp <- numeric(length(ch))
  for (i in seq_along(ch)) {
    p1 <- poly[i, ]; p2 <- poly[i + 1L, ]
    cp[i] <- (p2[1] - p1[1]) * (0 - p1[2]) - (p2[2] - p1[2]) * (0 - p1[1])
  }
  (all(cp >= -1e-12) || all(cp <= 1e-12))
}

# Fast vectorized OLS + HC3 intercept calculator for Y_mat (n_obs x n_outcomes) ~ 1 + dK + dE
batch_ols_hc3_intercept <- function(X, Y_mat) {
  n_obs <- nrow(X); df_res <- n_obs - ncol(X)
  XtX_inv <- solve(crossprod(X))
  B <- XtX_inv %*% crossprod(X, Y_mat)
  res <- Y_mat - X %*% B
  h <- rowSums((X %*% XtX_inv) * X)
  # OLS SE of intercept
  s2 <- colSums(res^2) / df_res
  se_ols <- sqrt(XtX_inv[1, 1] * s2)
  p_ols  <- 2 * pt(-abs(B[1, ] / se_ols), df = df_res)
  # HC3 SE of intercept: v_1 = first row of (X'X)^-1 X', so V_HC3[1,1] = sum_i (v_{1i}^2 * e_i^2 / (1 - h_i)^2)
  v1 <- as.numeric((XtX_inv %*% t(X))[1, ])
  w_hc3 <- (v1 / (1 - h))^2
  se_hc3 <- sqrt(as.numeric(crossprod(w_hc3, res^2)))
  p_hc3  <- 2 * pt(-abs(B[1, ] / se_hc3), df = df_res)
  list(alpha = B[1, ], se_ols = se_ols, p_ols = p_ols, se_hc3 = se_hc3, p_hc3 = p_hc3, h = h)
}

cols24 <- c(paste0(clean_cases, "_preRT"), paste0(clean_cases, "_3weeks"))
L24 <- t(lcpm297[, cols24]) # 24 x genes

eval_297_subset <- function(omit_case = "NONE", scale_mode = "SD24") {
  keep_cases <- setdiff(clean_cases, omit_case)
  if (scale_mode == "SD24") {
    Z <- scale(L24)
  } else {
    sub_cols <- c(paste0(keep_cases, "_preRT"), paste0(keep_cases, "_3weeks"))
    Z <- scale(L24[sub_cols, , drop = FALSE])
  }
  Z[, !is.finite(Z[1, ])] <- NA_real_

  sc_mod <- function(gs) {
    g <- intersect(gs, colnames(Z))
    if ("PKM" %in% g) g <- setdiff(g, "PKM2")
    rowMeans(Z[, g, drop = FALSE], na.rm = TRUE)
  }
  A_s <- sc_mod(get_mod("mTORC1_MetabCore"))
  M_s <- sc_mod(targets46)
  K_s <- sc_mod(get_mod("Mac_Marker"))
  E_s <- sc_mod(get_mod("Epi_Marker")) # 8-gene Epi_Marker!

  p_idx <- paste0(keep_cases, "_preRT"); w_idx <- paste0(keep_cases, "_3weeks")
  dA <- A_s[w_idx] - A_s[p_idx]
  dM <- M_s[w_idx] - M_s[p_idx]
  dK <- K_s[w_idx] - K_s[p_idx]
  dE <- E_s[w_idx] - E_s[p_idx]
  dD <- dA - dM

  dZ <- Z[w_idx, , drop = FALSE] - Z[p_idx, , drop = FALSE]
  idx_pool <- match(pool926, colnames(dZ))
  dZ_pool  <- dZ[, idx_pool, drop = FALSE]
  dM_nn    <- apply(nn1000,   2, function(gg) rowMeans(dZ_pool[, gg, drop = FALSE], na.rm = TRUE))
  dM_unif  <- apply(unif1000, 2, function(gg) rowMeans(dZ_pool[, gg, drop = FALSE], na.rm = TRUE))
  dD_nn    <- sweep(-dM_nn,   1, dA, "+")
  dD_unif  <- sweep(-dM_unif, 1, dA, "+")

  dDN <- dD - rowMeans(dD_nn)   # = mean(dM_nn) - dM
  dDU <- dD - rowMeans(dD_unif) # = mean(dM_unif) - dM

  X <- cbind(1, dK, dE)
  main_fit <- batch_ols_hc3_intercept(X, cbind(dD = dD, dA = dA, dM = dM, dDN = dDN, dDU = dDU))
  nn_D_fit <- batch_ols_hc3_intercept(X, dD_nn)
  un_D_fit <- batch_ols_hc3_intercept(X, dD_unif)
  nn_M_fit <- batch_ols_hc3_intercept(X, dM_nn)
  un_M_fit <- batch_ols_hc3_intercept(X, dM_unif)

  list(
    row = data.table(
      scale_mode = scale_mode, omitted_case = omit_case, n_pairs = length(keep_cases),
      origin_in_dK_dE_convex_hull = origin_in_hull(dK, dE),
      alpha_D = main_fit$alpha["dD"], p_ols_D = main_fit$p_ols["dD"], p_hc3_D = main_fit$p_hc3["dD"],
      alpha_DN = main_fit$alpha["dDN"], p_ols_DN = main_fit$p_ols["dDN"], p_hc3_DN = main_fit$p_hc3["dDN"],
      ci_hc3_DN_lo = main_fit$alpha["dDN"] - qt(0.975, nrow(X) - 3L) * main_fit$se_hc3["dDN"],
      ci_hc3_DN_hi = main_fit$alpha["dDN"] + qt(0.975, nrow(X) - 3L) * main_fit$se_hc3["dDN"],
      FixedA_NN20_OLS_lt05   = sum(nn_D_fit$p_ols < 0.05),
      FixedA_NN20_HC3_lt05   = sum(nn_D_fit$p_hc3 < 0.05),
      FixedA_Unif_OLS_lt05   = sum(un_D_fit$p_ols < 0.05),
      FixedA_Unif_HC3_lt05   = sum(un_D_fit$p_hc3 < 0.05),
      AFree_NN20_OLS_lt05    = sum(nn_M_fit$p_ols < 0.05),
      AFree_NN20_HC3_lt05    = sum(nn_M_fit$p_hc3 < 0.05),
      AFree_Unif_OLS_lt05    = sum(un_M_fit$p_ols < 0.05),
      AFree_Unif_HC3_lt05    = sum(un_M_fit$p_hc3 < 0.05)
    ),
    h_full = if (omit_case == "NONE" && scale_mode == "SD24") setNames(main_fit$h, keep_cases) else NULL,
    dE_full = if (omit_case == "NONE" && scale_mode == "SD24") setNames(dE, keep_cases) else NULL,
    dK_full = if (omit_case == "NONE" && scale_mode == "SD24") setNames(dK, keep_cases) else NULL
  )
}

full_sd24 <- eval_297_subset("NONE", "SD24")
h_vec <- full_sd24$h_full
loo_rows <- list(full_sd24$row[, orig_hat_h := NA_real_])
for (sc_m in c("SD24", "SD22")) {
  for (cc in clean_cases) {
    r <- eval_297_subset(cc, sc_m)$row
    r[, orig_hat_h := h_vec[cc]]
    loo_rows[[length(loo_rows) + 1L]] <- r
  }
}
loo_all12_dt <- rbindlist(loo_rows)
setorder(loo_all12_dt, scale_mode, -orig_hat_h)
fwrite(loo_all12_dt, file.path(OUT_DIR, "iv05_gse297038_all12_loo_and_convex_hull.tsv"), sep = "\t")

cat("\n[iv05] GSE297038 All-12 single-pair deletions & convex-hull check (SD24):\n")
print(loo_all12_dt[scale_mode == "SD24", .(omitted_case, round(orig_hat_h, 4), origin_in_dK_dE_convex_hull,
      round(alpha_D, 3), round(p_hc3_D, 4), FixedA_NN20_OLS_lt05, FixedA_Unif_OLS_lt05,
      FixedA_NN20_HC3_lt05, FixedA_Unif_HC3_lt05, round(p_hc3_DN, 4))])
cat("[iv05] DONE.\n")
