#!/usr/bin/env python3
"""Check code dependencies and verify generated tables, supplements and figures.

The full-delivery and mutation-test modes also require the private manuscript
and the internal review files. Use code-archive or post-production for a clone.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import sys
import tempfile
import xml.etree.ElementTree as ET
import zipfile

FROZEN_FIG4_SHA256 = "6e0291cb5074163245375d6e2ba795bdc16bf47aab55e794e733b3dcbeb627f8"
FROZEN_GA_SHA256 = "820b24f8de2f236200ed4ac8be96069fe4dd381dc93ffe48fed22829dee5a2c2"

# Byte-exact SHA-256 freeze dictionary for ALL 31 R9/R10 figure outputs in figures/
FROZEN_R9_FIGURES_SHA256 = {
    "Additional_file_8_Supplementary_Figures_S1_S3.pdf": "b29fc2c9e58446d7cbaa87b8b0e7613e89158fa8fcc20181df0b6d39f330338b",
    "Fig1.pdf": "480bf31dd17abab9695ceb3825c41ce89f00c0eab3c0758dc9517bac9032f17d",
    "Fig1.png": "622dda5862bfbead80d3fc1b2f258940e16594dd000c9fe62d7f9665a7119932",
    "Fig1.svg": "d213f83d13b3af076be812a073d503e075d93af1ac7fd158763b673540635da9",
    "Fig1_preview.png": "77abddd8a1a0a5aaac5fcc7aeebf593b90c12fbd4975bbfead92ed1a38d5ab33",
    "Fig2.pdf": "589e67d6f2403bcab95fbbf03345334eabbcbbd2e63682ff9245da66f5ba0829",
    "Fig2.png": "93dfd397743bcd041d00448312714e96c8eb07fd372fb9756201d9fa3149b230",
    "Fig2.svg": "c2e899e2b4a12e103b227000b2482c07df6c3e5aa28ecd93c5ebc286989a36ad",
    "Fig2_preview.png": "55c4f0f077455523379f74de05833f031483a35cbb788745ea29db8ab9ff5b50",
    "Fig3.pdf": "19f1a6656538972d30faa65380ccfb140578e80c8828730c8e33a6acd51157e9",
    "Fig3.png": "440566df04a47bb582747f1d3fb66e09fe098949b0bafdbe3a5542ec7d1c5431",
    "Fig3.svg": "0ddb62ae8bdcb222964b067cc9eb34e2cd29e43a7d918a814a01ae8b79a9bcc6",
    "Fig3_preview.png": "68b532355996ee4cf08df8e87837985677e12ec756e22a94092887459c17179f",
    "Fig4.pdf": FROZEN_FIG4_SHA256,
    "Fig5.pdf": "956e25eedc62be94d005948526594e05dde2e06e82d1aac16da00fd8688577ed",
    "Fig5.png": "3f967128e2e7284cf4a791d9d341f4f3bb902b0c127648a91ccff12bcd623432",
    "Fig5.svg": "9cf4d8347ce57d1d4cfbd2b161b6f076c7cbc21877909624b3539da7d5e57276",
    "Fig5_preview.png": "953643c371cb228dafc987c8a303e3556e091b4409b3b53481c4360aa3091999",
    "FigS1.pdf": "3a44cba52ae12f3b2b3c37aed3b743a135e9587bba16a55d34908142133131c9",
    "FigS1.png": "72666810909ea8bd5f17db6116e09c0746b9d7ec2ebee4e30f4aa1b6600f9538",
    "FigS1.svg": "8bb90c8e521201cc440760aa4669d115d58321a9bad8e61e90a6c71afae5c43c",
    "FigS1_preview.png": "a43f0c555a15ef0dc8a00e217fed07dcfe4ccec70a1b8f3686843303e08c8d4b",
    "FigS2.pdf": "aa081324d97148a34c399c2479d3b09eea5dcf7ebd62e185f9c276a6065603e0",
    "FigS2.png": "dea477799ddc62ffdd0674726ef18f751d6a2e46f35b9c9bc883172b0899e898",
    "FigS2.svg": "7116b1bae409447f43215ac74f17f96edb65738e6e64e1baf2af71c632c8b7a6",
    "FigS2_preview.png": "4024e4dc37a3194f14ad3a7ec38671fbe94dc4f58adf341398a59a6065603e0" if False else "4024e4dc37a3194f14ad3a7ec38671fbe94dc4f58adf341398a59a603343a163",
    "FigS3.pdf": "b81722b12db9fad3b7e897e68b1390a571ce3cdcb67916b541dcd0d804f74c9f",
    "FigS3.png": "71d9b4e88ec923ddb48fdcf326b30930be8ea02466f2ec1721bc7c474d0f50ad",
    "FigS3.svg": "02ccecef979b6088e4e204d086b42ee5a0b17bb57c96192635a2a396bf9af32c",
    "FigS3_preview.png": "f21c08685cb588667fb88900e0b9d0298e2ea1ffa9282e34d56d20bf9a5fde56",
    "Graphical_Abstract.svg": FROZEN_GA_SHA256,
}

OLD_FIG_SENTINEL_BYTES = b"%PDF-1.4\n%OLD_R7_OR_R8_REGRESSION_TEST_SENTINEL\n"
FORBIDDEN_OLD_FIG_SHA256 = {
    "Fig1.pdf": {
        "caceeb430c4962d7c1db309db6d51634b006512b8fd252f5842ca8a07476fa05",
        "4936d28bc94b0e16c0a549b04976d3a0f8ddc8e8b02b142bab9deca72f8316aa",
        hashlib.sha256(OLD_FIG_SENTINEL_BYTES).hexdigest(),
    },
    "Fig2.pdf": {
        "a162da8789be9d08d49cbdd0093a8cab2a4929d27ad41a6b9ad6ccb8d9cb9703",
        "85258563cdd0d5a4c2f8b88e20ae7eb50bf64e4b62f23082b88367c307e4ea15",
        hashlib.sha256(OLD_FIG_SENTINEL_BYTES).hexdigest(),
    },
    "Fig3.pdf": {
        "5e1d0994922cec5664f129e5d059a9afe1124812487fe91b7ad7cabea674c412",
        "14e137d0d3679149ef582fcaabd4481b489308bffe545a5652071955a965b524",
        hashlib.sha256(OLD_FIG_SENTINEL_BYTES).hexdigest(),
    },
    "Fig5.pdf": {
        "e1d640b9e374444ba55329a1b13ead6c3a11e47a8c3e8b0b9369c33169bc77bc",
        "5e459871eef5c36a59c73a601185041bb5f25820fe5b2f7358d5b0d4f0d6c10d",
        hashlib.sha256(OLD_FIG_SENTINEL_BYTES).hexdigest(),
    },
}

W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
M_NS = "http://schemas.openxmlformats.org/officeDocument/2006/math"


def review_readme(root: str) -> str:
    """Identify the delivery guide by purpose, independent of the review platform."""
    names = [name for name in os.listdir(root)
             if name.startswith("00_README_FOR_") and name.endswith("_ROUND11_REVIEW.md")]
    if len(names) > 1:
        raise ValueError("Ambiguous delivery guide")
    return names[0] if names else "00_README_FOR_ROUND11_REVIEW.md"


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path: str) -> list:
    opener = (lambda p: gzip.open(p, "rt", encoding="utf-8")) if path.endswith(".gz") else (lambda p: open(p, "r", encoding="utf-8"))
    with opener(path) as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        rows = []
        for row in rdr:
            clean = {k.strip('"'): (v.strip('"') if v is not None else "") for k, v in row.items() if k is not None}
            rows.append(clean)
        return rows


def count_docx_abstract_words(root: ET.Element) -> int:
    in_abs = False
    words = []
    for p in root.findall(f".//{{{W_NS}}}body/{{{W_NS}}}p"):
        txt = "".join(t.text or "" for t in p.findall(f".//{{{W_NS}}}t")).strip()
        if not txt:
            continue
        pstyle = p.find(f"./{{{W_NS}}}pPr/{{{W_NS}}}pStyle")
        sid = pstyle.attrib.get(f"{{{W_NS}}}val", "") if pstyle is not None else ""
        if sid == "Heading2" and txt.lower() == "abstract":
            in_abs = True
            continue
        if in_abs and sid in ("Heading1", "Heading2"):
            break
        if in_abs:
            cleaned = re.sub(r"^(Background|Results|Conclusions)\s*:?\s*", "", txt, flags=re.I).strip()
            if cleaned:
                words.extend(cleaned.split())
    return len(words)


def extract_r_c_vector(r_text: str, var_name: str) -> list:
    m = re.search(rf"\b{re.escape(var_name)}\s*<-\s*c\(([^()]*)\)", r_text)
    if not m:
        return []
    return re.findall(r'"([^"]+)"', m.group(1))


class Verifier:
    def __init__(self, root: str):
        self.root = os.path.abspath(root)
        self.fails = []
        self.warns = []
        self.passes = 0

    def ok(self, condition: bool, tag: str, msg: str) -> bool:
        if condition:
            self.passes += 1
            return True
        self.fails.append(f"[{tag}] {msg}")
        return False

    def check_file(self, rel_path: str, tag: str = "MISSING_FILE", min_bytes: int = 10) -> str:
        full = os.path.join(self.root, rel_path)
        exists = os.path.isfile(full)
        size = os.path.getsize(full) if exists else 0
        self.ok(exists and size >= min_bytes, tag, f"Missing or empty required file: {rel_path} (bytes={size})")
        return full

    # --------------------------------------------------------------------------
    # Mode 1: code-archive
    # --------------------------------------------------------------------------
    def verify_code_archive(self) -> None:
        req_files = [
            "run_all_R10.sh",
            "README_REPRODUCIBILITY.md",
            "verify_package_integrity_R10.py",
            "scripts/00_config.R",
            "scripts/01_perturbation_and_compartment_discovery_R10.R",
            "scripts/02_scrna_umaps_spatial_and_cna_R10.R",
            "scripts/03_ccrt_longitudinal_remodeling_R10.R",
            "scripts/04_clinical_endpoints_and_myeloid_benchmarks_R10.R",
            "scripts/05_draw_publication_figures_R10.py",
            "scripts/06_build_human_genomics_submission_R10.R",
            "scripts/07_export_native_ooxml_docx_R10.py",
            "ref_data/dgidb_module_interactions_ref.tsv",
            "ref_data/frozen_p2_assets/Fig4.pdf",
            "ref_data/frozen_p2_assets/Graphical_Abstract.svg",
        ]
        for rf in req_files:
            self.check_file(rf, tag="CODE_ARCHIVE_FILE")

        ref_f4 = os.path.join(self.root, "ref_data/frozen_p2_assets/Fig4.pdf")
        if os.path.isfile(ref_f4):
            self.ok(
                sha256_file(ref_f4) == FROZEN_FIG4_SHA256,
                "NC4_FROZEN_ASSET_TAMPER",
                f"ref_data/frozen_p2_assets/Fig4.pdf SHA-256 mismatch: got {sha256_file(ref_f4)}, expected {FROZEN_FIG4_SHA256}",
            )
        ref_ga = os.path.join(self.root, "ref_data/frozen_p2_assets/Graphical_Abstract.svg")
        if os.path.isfile(ref_ga):
            self.ok(
                sha256_file(ref_ga) == FROZEN_GA_SHA256,
                "NC4_FROZEN_ASSET_TAMPER",
                f"ref_data/frozen_p2_assets/Graphical_Abstract.svg SHA-256 mismatch: got {sha256_file(ref_ga)}, expected {FROZEN_GA_SHA256}",
            )

        prod_scripts = ["run_all_R10.sh"] + [f"scripts/{x}" for x in [
            "00_config.R",
            "01_perturbation_and_compartment_discovery_R10.R",
            "02_scrna_umaps_spatial_and_cna_R10.R",
            "03_ccrt_longitudinal_remodeling_R10.R",
            "04_clinical_endpoints_and_myeloid_benchmarks_R10.R",
            "05_draw_publication_figures_R10.py",
            "06_build_human_genomics_submission_R10.R",
            "07_export_native_ooxml_docx_R10.py",
        ]]
        for ps in prod_scripts:
            fp = os.path.join(self.root, ps)
            if not os.path.isfile(fp):
                continue
            with open(fp, "r", encoding="utf-8") as fh:
                content = fh.read()
            self.ok(
                "/Volumes/" not in content and "/Users/" not in content,
                "HARDCODED_HOST_PATH",
                f"Hardcoded /Volumes/ or /Users/ path found in production script {ps}",
            )
            for idx, ln in enumerate(content.splitlines(), 1):
                s = ln.strip()
                if s.startswith("#"):
                    continue
                self.ok(
                    "independent_validation" not in s,
                    "IV_COUPLING",
                    f"Production script {ps}:{idx} references independent_validation/: {s}",
                )

    # --------------------------------------------------------------------------
    # Mode 2: post-production
    # --------------------------------------------------------------------------
    def verify_post_production(self) -> None:
        self.verify_code_archive()

        critical_tables = [
            "results/01_frozen_gene_modules.tsv",
            "results/01_discovery_compartment_gene_table.tsv",
            "results/01_gse235046_multibackground_enrichment.tsv",
            "results/01_bmdm_2x2_permutation_and_welch.tsv",
            "results/01_discovery_threshold_grid_9rules.tsv",
            "results/01_legacy_hallmark_mtorc1_isr_retraction_audit.tsv",
            "results/02_scrna_compartment_segregation.tsv",
            "results/02_scrna_progression_trends.tsv",
            "results/02_scrna_sample_and_donor_inventory.tsv",
            "results/02_gse297041_umap_cells_81420.tsv.gz",
            "results/02_external14_3tier_summary.tsv",
            "results/02_external14_3tier_donor_scores.tsv",
            "results/02_external14_tier3_cell_totals.tsv",
            "results/02_gse316098_normal_vs_tumor_tests.tsv",
            "results/02_visium_archive_coordinate_audit.tsv",
            "results/03_latest12_all_donors_evaluability.tsv",
            "results/03_latest7_donor_component_summary.tsv",
            "results/03_longitudinal_cell_cutoff_sensitivity.tsv",
            "results/03_gse297041_composition_sensitivity_r8.tsv",
            "results/03_same_myeloid_subtype_longitudinal.tsv",
            "results/03_synthetic_bulk_decomposition.tsv",
            "results/03_gse297038_paired_tests.tsv",
            "results/03_gse297038_change_score_regressions.tsv",
            "results/03_gse297038_all12_loo_and_convex_hull.tsv",
            "results/03_gse297038_hull_vertices.tsv",
            "results/03_longitudinal_myeloid_comparators_audit.tsv",
            "results/04_tcga_denominator_flow.tsv",
            "results/04_tcga_D_variance_decomposition.tsv",
            "results/04_cox_A_M_D_AM_direct_comparison.tsv",
            "results/04_tcga_same_patient_RoR_D_vs_A.tsv",
            "results/04_tcga_direct_lipo8_vs_glyco5_ror.tsv",
            "results/04_tcga_stacked_cox_endpoint_dissociation.tsv",
            "results/04_tcga_time_varying_ror_audit.tsv",
            "results/04_tcga_ipcw_rmst_audit.tsv",
            "results/04_tcga_response_multivariable_logit.tsv",
            "results/04_tcga_ipw_bootstrap_diagnostics.tsv",
            "results/04_tcga_ridge_cv_and_calibration.tsv",
            "results/04_gse44001_adjustment_trajectory.tsv",
            "results/04_tcga_m2_purity_and_100k_strict.tsv",
            "results/04_tcga_m2_strict2493_purity289_nulls.tsv",
            "results/04_tcga_m2_purity_boot3000_bonf4.tsv",
            "results/04_tcga_afree_myeloid_specificity_benchmark.tsv",
            "results/04_bulk_split_half_reliability.tsv",
            "results/05_panel_data_provenance_R9.tsv",
        ]
        for ct in critical_tables:
            self.check_file(ct, tag="NC1_MISSING_TABLE")

        # 1. Clinical denominator & A vs D vs A+M checks
        p_amd = os.path.join(self.root, "results/04_cox_A_M_D_AM_direct_comparison.tsv")
        if os.path.isfile(p_amd):
            rows = read_tsv(p_amd)
            j13_os = [r for r in rows if r.get("endpoint") == "OS" and r.get("specification") == "Joint13_283"]
            self.ok(len(j13_os) == 1, "NC2_WRONG_DENOMINATOR", "Missing OS Joint13_283 row in 04_cox_A_M_D_AM_direct_comparison.tsv")
            if j13_os:
                r = j13_os[0]
                self.ok(int(float(r["n"])) == 283, "NC2_WRONG_DENOMINATOR", f"OS Joint13_283 denominator must be 283 (not 289), got {r['n']}")
                self.ok(int(float(r["events"])) == 67, "NC2_WRONG_DENOMINATOR", f"OS Joint13_283 events must be 67, got {r['events']}")
                self.ok(float(r["A_AIC"]) < float(r["D_AIC"]), "STAT_INVARIANT", f"Expected A_AIC < D_AIC on OS Joint13_283")
                self.ok(0.075 < float(r["Wald_exact_constraint_p"]) < 0.078, "STAT_INVARIANT", f"Unexpected Wald_exact_constraint_p={r['Wald_exact_constraint_p']}")

        p_df = os.path.join(self.root, "results/04_tcga_denominator_flow.tsv")
        if os.path.isfile(p_df):
            df_map = {r["subset_id"]: int(float(r["n"])) for r in read_tsv(p_df)}
            expected_n = {
                "Primary_HiSeqV2_303": 303,
                "Survival_CDR_302": 302,
                "Baseline_Complete_295": 295,
                "Positive_FollowUp_284": 284,
                "ABSOLUTE_Matched_289": 289,
                "Joint_Complete_283": 283,
                "Response_Evaluable_210": 210,
                "Response_BaseComplete_208": 208,
            }
            for k, exp_v in expected_n.items():
                self.ok(df_map.get(k) == exp_v, "NC2_WRONG_DENOMINATOR", f"Denominator flow {k} expected {exp_v}, got {df_map.get(k)}")

        # 2. Same-patient 4-model R(D)/R(A) AND exact IPCW-RMST Kish ESS (83.01 / 75.45)
        p_rda = os.path.join(self.root, "results/04_tcga_same_patient_RoR_D_vs_A.tsv")
        if os.path.isfile(p_rda):
            rows = read_tsv(p_rda)
            x9 = [r for r in rows if r.get("comparison") == "R(D)_vs_R(A)_BaseK_X9"]
            self.ok(len(x9) == 1, "STAT_INVARIANT", "Missing R(D)_vs_R(A)_BaseK_X9 in 04_tcga_same_patient_RoR_D_vs_A.tsv")
            if x9:
                r = x9[0]
                self.ok(int(float(r["n"])) == 295, "NC2_WRONG_DENOMINATOR", f"R(D)_vs_R(A)_BaseK_X9 n expected 295, got {r['n']}")
                self.ok(0.9980 <= float(r["direct_ratio_left_over_right"]) <= 0.9996, "STAT_INVARIANT", f"R(D)/R(A) expected ~0.9988, got {r['direct_ratio_left_over_right']}")

        p_rmst = os.path.join(self.root, "results/04_tcga_ipcw_rmst_audit.tsv")
        if os.path.isfile(p_rmst):
            r_rmst = [r for r in read_tsv(p_rmst) if r.get("tau_years") == "5" and r.get("quantity") == "DiD_years"]
            self.ok(len(r_rmst) == 1, "NC11_WRONG_IPCW_ESS", "Missing 5y DiD_years row in 04_tcga_ipcw_rmst_audit.tsv")
            if r_rmst:
                rr = r_rmst[0]
                self.ok(
                    int(float(rr.get("positive_OS", 0))) == 105
                    and int(float(rr.get("positive_PFI", 0))) == 107
                    and abs(float(rr.get("ESS_OS", 0)) - 83.0128) < 0.05
                    and abs(float(rr.get("ESS_PFI", 0)) - 75.4511) < 0.05,
                    "NC11_WRONG_IPCW_ESS",
                    f"5y IPCW-RMST positive/ESS must be 105/107 & 83.01/75.45: got {rr}",
                )

        # 3. BMDM K Welch & 8-df CI, Tier-3 40,719/7,831 cells, 351 dynamic pseudobulks, & 4-vertex hull
        p_bmdm_w = os.path.join(self.root, "results/01_bmdm_2x2_permutation_and_welch.tsv")
        if os.path.isfile(p_bmdm_w):
            kr = [r for r in read_tsv(p_bmdm_w) if r.get("module") == "Mac_Marker"]
            self.ok(
                len(kr) == 1
                and abs(float(kr[0]["ci_welch_low"]) - (-0.622004)) < 1e-3
                and abs(float(kr[0]["ci_welch_high"]) - (-0.533429)) < 1e-3
                and abs(float(kr[0]["ci_df8_low"]) - (-0.616674)) < 1e-3
                and abs(float(kr[0]["ci_df8_high"]) - (-0.538759)) < 1e-3,
                "STAT_INVARIANT",
                f"BMDM K Welch / 8-df CI mismatch: {kr}",
            )

        p_t3t = os.path.join(self.root, "results/02_external14_tier3_cell_totals.tsv")
        if os.path.isfile(p_t3t):
            tr = read_tsv(p_t3t)
            self.ok(
                len(tr) == 1 and int(tr[0]["total_epi_cells"]) == 40719 and int(tr[0]["total_mye_cells"]) == 7831,
                "NC2_WRONG_DENOMINATOR",
                f"Tier 3 total cells must be 40,719 epi & 7,831 mye: got {tr}",
            )

        # Dynamic recount of 351 donor*visit*cluster pseudobulks & donor 321 from 81,420-cell table
        p_umap = os.path.join(self.root, "results/02_gse297041_umap_cells_81420.tsv.gz")
        if os.path.isfile(p_umap):
            donors, visits, clusters, pbulks = set(), set(), set(), set()
            n_cells, n_321 = 0, 0
            with gzip.open(p_umap, "rt", encoding="utf-8") as gzf:
                rdr = csv.DictReader(gzf, delimiter="\t")
                for row in rdr:
                    n_cells += 1
                    pid, tp, cl = row["patient_id"], row["timepoint"], row["cluster"]
                    donors.add(pid)
                    visits.add((pid, tp))
                    clusters.add(cl)
                    pbulks.add((pid, tp, cl))
                    if pid == "321":
                        n_321 += 1
            self.ok(
                n_cells == 81420 and len(donors) == 10 and len(visits) == 18 and len(clusters) == 25 and len(pbulks) == 351 and n_321 == 1155,
                "STAT_INVARIANT",
                f"Dynamic GSE297041 UMAP recount mismatch: cells={n_cells}, donors={len(donors)}, visits={len(visits)}, clusters={len(clusters)}, pseudobulks={len(pbulks)}, d321={n_321}",
            )

        # Dynamic check of 92 provenance checkpoints covering 24 panel keys
        p_prov = os.path.join(self.root, "results/05_panel_data_provenance_R9.tsv")
        if os.path.isfile(p_prov):
            prows = read_tsv(p_prov)
            panel_keys = {(r["figure"], r["panel"]) for r in prows}
            self.ok(
                len(prows) == 92 and len(panel_keys) == 24,
                "STAT_INVARIANT",
                f"Provenance ledger expected 92 key checkpoints across 24 panel keys, got {len(prows)} rows / {len(panel_keys)} keys",
            )

        p_hv = os.path.join(self.root, "results/03_gse297038_hull_vertices.tsv")
        if os.path.isfile(p_hv):
            hvr = read_tsv(p_hv)
            verts = {r["case_id"][-6:] for r in hvr if r.get("is_hull_vertex") == "TRUE"}
            self.ok(
                verts == {"854828", "852395", "857890", "856882"},
                "STAT_INVARIANT",
                f"GSE297038 2D convex hull vertices expected {{854828,852395,857890,856882}}, got {verts}",
            )

        # Stage 48 exact q24 columns in 02_scrna_progression_trends.tsv
        p_stg = os.path.join(self.root, "results/02_scrna_progression_trends.tsv")
        if os.path.isfile(p_stg):
            srows = read_tsv(p_stg)
            n_ex13 = sum(1 for r in srows if r.get("q24_exact_OM13", "NA") not in ("", "NA"))
            n_ex10 = sum(1 for r in srows if r.get("q24_exact_OM10", "NA") not in ("", "NA"))
            self.ok(
                len(srows) == 36 and n_ex13 == 24 and n_ex10 == 24,
                "NC19_AF3_EXACT_Q24_ARCHIVE_SCOPE",
                f"02_scrna_progression_trends.tsv must carry 24+24=48 exact q24 values across 36 rows, got {n_ex13}+{n_ex10}",
            )

        # 4. Myeloid q4 / q37 & 2,495-row strict2493 nulls check
        p_m2 = os.path.join(self.root, "results/04_tcga_m2_purity_and_100k_strict.tsv")
        if os.path.isfile(p_m2):
            rows = read_tsv(p_m2)
            q_raw = [r for r in rows if r.get("scheme") == "NN20_1000_Raw302" and r.get("deconv_output") == "Macrophage M2_QUANTISEQ"]
            q_pur = [r for r in rows if r.get("scheme") == "Strict100k_2493_Purity289" and r.get("deconv_output") == "Macrophage M2_QUANTISEQ"]
            self.ok(len(q_raw) == 1 and abs(float(q_raw[0]["q4_BH"]) - 0.007992) < 1e-4,
                    "NC5_WRONG_Q4_VALUE", f"NN20_1000_Raw302 QUANTISEQ q4_BH expected ~0.007992, got {q_raw[0]['q4_BH'] if q_raw else 'MISSING'}")
            self.ok(len(q_pur) == 1 and int(float(q_pur[0]["n"])) == 289 and int(float(q_pur[0]["n_null_sets"])) == 2493 and abs(float(q_pur[0]["q37_BH"]) - 0.024726) < 1e-4,
                    "NC5_WRONG_Q4_VALUE", f"Strict100k_2493_Purity289 QUANTISEQ mismatch: {q_pur[0] if q_pur else 'MISSING'}")

        p_n2493 = os.path.join(self.root, "results/04_tcga_m2_strict2493_purity289_nulls.tsv")
        if os.path.isfile(p_n2493):
            nrows = read_tsv(p_n2493)
            self.ok(len(nrows) == 2495 and nrows[0].get("set_id") == "M" and nrows[1].get("set_id") == "K",
                    "STAT_INVARIANT", f"04_tcga_m2_strict2493_purity289_nulls.tsv must have 2,495 rows, got {len(nrows)}")

        # 5. Byte-Exact Freeze of ALL 31 Figures (P2 masters -> NC4; Old R7/R8 regression -> NC3; Any R9 figure byte change -> NC22)
        for f4_rel in ("figures/Fig4.pdf", "submission_Human_Genomics/Figures/Fig4.pdf"):
            fp = self.check_file(f4_rel, tag="NC4_FROZEN_ASSET_TAMPER")
            if os.path.isfile(fp):
                self.ok(sha256_file(fp) == FROZEN_FIG4_SHA256, "NC4_FROZEN_ASSET_TAMPER",
                        f"Frozen {f4_rel} SHA-256 altered! Got {sha256_file(fp)}, expected {FROZEN_FIG4_SHA256}")
        for ga_rel in ("figures/Graphical_Abstract.svg", "submission_Human_Genomics/Graphical_Abstract/Graphical_Abstract.svg"):
            fp = self.check_file(ga_rel, tag="NC4_FROZEN_ASSET_TAMPER")
            if os.path.isfile(fp):
                self.ok(sha256_file(fp) == FROZEN_GA_SHA256, "NC4_FROZEN_ASSET_TAMPER",
                        f"Frozen {ga_rel} SHA-256 altered! Got {sha256_file(fp)}, expected {FROZEN_GA_SHA256}")

        for fn, exp_sha in sorted(FROZEN_R9_FIGURES_SHA256.items()):
            if fn in ("Fig4.pdf", "Graphical_Abstract.svg"):
                continue
            f_prod = self.check_file(f"figures/{fn}", tag="FIGURE_MISSING")
            if not os.path.isfile(f_prod):
                continue
            h_prod = sha256_file(f_prod)
            old_set = FORBIDDEN_OLD_FIG_SHA256.get(fn, set())
            if fn in ("Fig1.pdf", "Fig2.pdf", "Fig3.pdf", "Fig5.pdf"):
                f_sub = self.check_file(f"submission_Human_Genomics/Figures/{fn}", tag="FIGURE_MISSING")
                h_sub = sha256_file(f_sub) if os.path.isfile(f_sub) else ""
                self.ok(h_prod == h_sub, "FIGURE_DESYNC", f"figures/{fn} != submission_Human_Genomics/Figures/{fn}")
                if h_prod in old_set or h_sub in old_set:
                    self.ok(False, "NC3_OLD_FIG_REGRESSION", f"{fn} regressed to old R7/P2 or old R8 figure hash ({h_sub})")
                else:
                    self.ok(h_prod == exp_sha and h_sub == exp_sha, "NC22_R9_FROZEN_FIGURE_TAMPER",
                            f"Frozen R9/R10 figure {fn} byte-altered! Got {h_sub}, expected {exp_sha}")
            elif fn == "Additional_file_8_Supplementary_Figures_S1_S3.pdf":
                f_sub = self.check_file(f"submission_Human_Genomics/Additional_files/{fn}", tag="AF8_MISSING")
                h_sub = sha256_file(f_sub) if os.path.isfile(f_sub) else ""
                self.ok(h_prod == h_sub, "AF8_DESYNC", "figures/AF8 != submission_Human_Genomics/Additional_files/AF8")
                if h_sub == "20ec4612176cd8916e0944e28a889b8fa025e5033f6ee9c48b5f57e981af1675":
                    self.ok(False, "NC3_OLD_FIG_REGRESSION", "AF8 regressed to old R8 supplementary PDF hash!")
                else:
                    self.ok(h_prod == exp_sha and h_sub == exp_sha, "NC22_R9_FROZEN_FIGURE_TAMPER",
                            f"Frozen R9/R10 AF8 PDF byte-altered! Got {h_sub}, expected {exp_sha}")
            else:
                self.ok(h_prod == exp_sha, "NC22_R9_FROZEN_FIGURE_TAMPER",
                        f"Frozen R9/R10 figure asset figures/{fn} byte-altered! Got {h_prod}, expected {exp_sha}")

        for qa_base in ("Fig1", "Fig2", "Fig3", "Fig5", "FigS1", "FigS2", "FigS3"):
            qp = self.check_file(f"figures/qa/{qa_base}_qa.json", tag="QA_JSON_MISSING")
            if os.path.isfile(qp):
                with open(qp, "r", encoding="utf-8") as fh:
                    qd = json.load(fh)
                self.ok(qd.get("out_of_bounds_count") == 0, "FIGURE_QA_FAIL", f"{qa_base} out_of_bounds_count={qd.get('out_of_bounds_count')}")
                self.ok(float(qd.get("min_fontsize_pt", 0.0)) >= 6.5 - 1e-6, "FIGURE_QA_FAIL", f"{qa_base} min_fontsize_pt={qd.get('min_fontsize_pt')} < 6.5 pt")
                self.ok(float(qd.get("min_linewidth_pt", 0.0)) > 0.25, "FIGURE_QA_FAIL", f"{qa_base} min_linewidth_pt={qd.get('min_linewidth_pt')} <= 0.25 pt")
                self.ok(abs(float(qd.get("width_mm", 0.0)) - 170.0) < 0.1, "FIGURE_QA_FAIL", f"{qa_base} width_mm={qd.get('width_mm')} != 170.0 mm")
                if qa_base == "Fig1":
                    self.ok(qd.get("fig1a_zero_hit_dashes_drawn") == 15, "FIGURE_QA_FAIL", "Fig1A expected 15 zero-hit dashes")
                    self.ok(qd.get("fig1d_total_orthologs") == 538 and float(qd.get("fig1d_min_marker_clearance_pt", 0)) > 2.0,
                            "FIGURE_QA_FAIL", f"Fig1D 538-ortholog clearance check failed: {qd}")
                if qa_base == "Fig2":
                    l_cnts = qd.get("fig2a_lineage_counts", {})
                    self.ok(
                        qd.get("fig2a_total_plotted_cells") == 81420
                        and len(l_cnts) == 12
                        and sum(int(v) for v in l_cnts.values()) == 81420
                        and all(k in l_cnts and int(l_cnts[k]) > 0 for k in ("NK", "B_pDC_candidate", "plasma")),
                        "NC9_UMAP_LINEAGE_MISSING",
                        f"Fig2A UMAP must plot all 12 lineages summing to 81,420 cells: got {qd.get('fig2a_total_plotted_cells')}",
                    )

        # 6. Additional files 1-8 (including AF3 48/48 exact q24 values)
        af_csvs = [
            "submission_Human_Genomics/Additional_files/Additional_file_1_Frozen_Gene_Modules.csv",
            "submission_Human_Genomics/Additional_files/Additional_file_2_GSE235046_Pathway_Decomposition.csv",
            "submission_Human_Genomics/Additional_files/Additional_file_3_scRNA_and_GeoMx_Segregation.csv",
            "submission_Human_Genomics/Additional_files/Additional_file_4_Visium_GSE208654_Summary.csv",
            "submission_Human_Genomics/Additional_files/Additional_file_5_CCRT_Longitudinal_Remodeling.csv",
            "submission_Human_Genomics/Additional_files/Additional_file_6_Clinical_Models_Reliability_and_Nulls.csv",
        ]
        for ac in af_csvs:
            fp = self.check_file(ac, tag="AF_CSV_MISSING")
            if os.path.isfile(fp):
                with open(fp, "r", encoding="utf-8-sig") as fh:
                    rows = list(csv.reader(fh))
                self.ok(len(rows) >= 5, "AF_CSV_EMPTY", f"{ac} has too few rows ({len(rows)})")
                blanks = sum(1 for r in rows for c in r if c == "")
                self.ok(blanks == 0, "AF_CSV_BLANK_CELL", f"{ac} contains {blanks} blank cells (must use explicit NA)")
                widths = {len(r) for r in rows}
                self.ok(len(widths) == 1, "AF_CSV_WIDTH_MISMATCH", f"{ac} has unequal column counts {widths}")

        # Verify AF3 archives all 48 family-specific exact q24 values across 36 scRNA_Stage_Trends rows
        af3_p = os.path.join(self.root, "submission_Human_Genomics/Additional_files/Additional_file_3_scRNA_and_GeoMx_Segregation.csv")
        if os.path.isfile(af3_p):
            with open(af3_p, "r", encoding="utf-8-sig") as fh:
                af3_rows = [r for r in csv.DictReader(fh) if r.get("table_section") == "scRNA_Stage_Trends"]
            n_om13_ex, n_om10_ex = 0, 0
            epi_a_ok = False
            for r in af3_rows:
                nt = r.get("method_and_multiplicity_notes", "")
                m13 = re.search(r"exact_perm_BH_q24_OM13=([0-9.]+|NA)", nt)
                m10 = re.search(r"exact_perm_BH_q24_OM10=([0-9.]+|NA)", nt)
                if m13 and m13.group(1) != "NA":
                    n_om13_ex += 1
                if m10 and m10.group(1) != "NA":
                    n_om10_ex += 1
                if r.get("cohort_or_scope") == "GSE208653" and r.get("endpoint_or_contrast") == "Epithelial_vs_StageRank" and r.get("entity_or_module") == "mTORC1_MetabCore":
                    if m13 and m10 and m13.group(1) == "0.148413" and m10.group(1) == "0.296825":
                        epi_a_ok = True
            self.ok(
                len(af3_rows) == 36 and n_om13_ex == 24 and n_om10_ex == 24 and epi_a_ok,
                "NC19_AF3_EXACT_Q24_ARCHIVE_SCOPE",
                f"AF3 scRNA_Stage_Trends must archive all 48 exact q24 values (24 OM13 + 24 OM10, incl. GSE208653 Epi A 0.148413 & 0.296825), got rows={len(af3_rows)}, OM13={n_om13_ex}, OM10={n_om10_ex}, epi_a_ok={epi_a_ok}",
            )

        af5_p = os.path.join(self.root, "submission_Human_Genomics/Additional_files/Additional_file_5_CCRT_Longitudinal_Remodeling.csv")
        if os.path.isfile(af5_p):
            with open(af5_p, "r", encoding="utf-8-sig") as fh:
                for row in csv.DictReader(fh):
                    if row.get("table_section") == "Longitudinal_Comparators_1000":
                        self.ok(
                            row.get("p_nominal") == "NA",
                            "NC6_AF5_P_NOMINAL_LEAK",
                            f"AF5 Longitudinal_Comparators_1000 leaked rejection fraction into p_nominal: {row.get('p_nominal')}",
                        )

        af6_p = os.path.join(self.root, "submission_Human_Genomics/Additional_files/Additional_file_6_Clinical_Models_Reliability_and_Nulls.csv")
        if os.path.isfile(af6_p):
            with open(af6_p, "r", encoding="utf-8-sig") as fh:
                af6_rows = list(csv.DictReader(fh))
            lg_rows = [r for r in af6_rows if r.get("entity_or_module") == "z_L8_over_z_G5"]
            self.ok(
                len(lg_rows) == 1
                and lg_rows[0].get("table_section") == "SamePatient_4Model_RoR_Lipo8_vs_Glyco5"
                and "beyond A alone" not in lg_rows[0].get("method_and_multiplicity_notes", ""),
                "NC10_AF6_LIPO_GLYCO_MISLABEL",
                f"AF6 z_L8_over_z_G5 row mislabeled as D_vs_A or 'beyond A alone': {lg_rows}",
            )
            rmst_5y_rows = [r for r in af6_rows if r.get("table_section") == "IPCW_RMST_Sensitivity" and r.get("endpoint_or_contrast") == "tau_5y"]
            self.ok(
                len(rmst_5y_rows) >= 1
                and all("83.0/75.5" in r.get("method_and_multiplicity_notes", "") and "82.4/74.7" not in r.get("method_and_multiplicity_notes", "") for r in rmst_5y_rows),
                "NC11_WRONG_IPCW_ESS",
                "AF6 IPCW_RMST_Sensitivity tau_5y must report dynamic Kish ESS 83.0/75.5 (not stale 82.4/74.7)",
            )

        af7_p = self.check_file("submission_Human_Genomics/Additional_files/Additional_file_7_Reproducible_Code_Archive.zip", tag="AF7_MISSING")
        if os.path.isfile(af7_p):
            with zipfile.ZipFile(af7_p, "r") as zf:
                bad_crc = zf.testzip()
                self.ok(bad_crc is None, "AF7_CRC_FAIL", f"AF7 failed CRC on {bad_crc}")
                names = set(zf.namelist())
                self.ok("SHA256_MANIFEST_AF7.txt" in names, "AF7_MANIFEST_MISSING", "SHA256_MANIFEST_AF7.txt missing inside AF7")
                self.ok(not any(os.path.basename(n).startswith("._") for n in names), "AF7_APPLEDOUBLE", "AppleDouble ._* leaked into AF7")
                if "SHA256_MANIFEST_AF7.txt" in names:
                    m_txt = zf.read("SHA256_MANIFEST_AF7.txt").decode("utf-8")
                    m_entries = [ln.strip().split("  ", 1) for ln in m_txt.splitlines() if ln.strip()]
                    self.ok(len(m_entries) == 14 and len(names) == 15, "AF7_MANIFEST_INCOMPLETE",
                            f"AF7 expected 14 manifest entries (15 total), got {len(m_entries)} / {len(names)}")
                    for exp_sha, arc in m_entries:
                        self.ok(arc in names, "AF7_MANIFEST_MISMATCH", f"AF7 manifest member {arc} missing from archive")
                        if arc in names:
                            got_sha = hashlib.sha256(zf.read(arc)).hexdigest()
                            self.ok(got_sha == exp_sha, "AF7_MANIFEST_MISMATCH", f"AF7 {arc} SHA mismatch: {got_sha} != {exp_sha}")

    # --------------------------------------------------------------------------
    # Automated 67-Check Module, Gene-Set, Formula & Overlap Identity Verification
    # --------------------------------------------------------------------------
    def _verify_module_and_formula_identity(self) -> None:
        af1_p = os.path.join(self.root, "submission_Human_Genomics/Additional_files/Additional_file_1_Frozen_Gene_Modules.csv")
        res_p = os.path.join(self.root, "results/01_frozen_gene_modules.tsv")
        s01_p = os.path.join(self.root, "scripts/01_perturbation_and_compartment_discovery_R10.R")
        s02_p = os.path.join(self.root, "scripts/02_scrna_umaps_spatial_and_cna_R10.R")
        s04_p = os.path.join(self.root, "scripts/04_clinical_endpoints_and_myeloid_benchmarks_R10.R")
        if not all(os.path.isfile(x) for x in (af1_p, res_p, s01_p, s02_p, s04_p)):
            return

        with open(af1_p, "r", encoding="utf-8-sig") as fh:
            af_rows = [r for r in csv.DictReader(fh) if r.get("record_type") == "Module_Registry"]
        res_rows = read_tsv(res_p)
        c1 = open(s01_p, "r", encoding="utf-8").read()
        c2 = open(s02_p, "r", encoding="utf-8").read()
        c4 = open(s04_p, "r", encoding="utf-8").read()

        reg = {}
        for r in af_rows:
            reg.setdefault(r["module_or_screen"], []).append(r["human_symbol"])
        for m, syms in reg.items():
            self.ok(len(syms) == len(set(syms)), "MODULE_DUPLICATE_SYMBOL", f"Duplicate symbol in AF1 {m}: {syms}")
        reg_sets = {m: set(v) for m, v in reg.items()}

        # Check results/01 and scripts/01 against AF1 across all registered modules
        for m, exp_set in sorted(reg_sets.items()):
            res_list = [r["human_symbol"] for r in res_rows if r.get("module") == m]
            tag_m = "NC13_K_SYMBOL_MISMATCH" if m == "Mac_Marker" else ("NC14_EPI_MARKER_KRT14" if m == "Epi_Marker" else "MODULE_REGISTRY_MISMATCH")
            self.ok(set(res_list) == exp_set and len(res_list) == len(exp_set), tag_m,
                    f"results/01_frozen_gene_modules.tsv {m} mismatch vs AF1")
            if re.search(rf"^{re.escape(m)}\s*<-\s*c\(", c1, re.M):
                c1_list = extract_r_c_vector(c1, m)
                self.ok(set(c1_list) == exp_set and len(c1_list) == len(exp_set), tag_m,
                        f"scripts/01 {m} mismatch vs AF1: {c1_list}")

        exp_sizes = [
            ("Mtx_Mac", 46), ("Mtx_Epi", 31), ("Mac_Marker", 13), ("Epi_Marker", 8),
            ("CAF_Marker", 8), ("Prolif_Core", 11), ("Hypoxia_NoOverlap", 10),
            ("mTORC1_MetabCore", 14), ("mTOR_Glyco5", 6), ("mTOR_Lipo8", 8),
        ]
        for m, n_exp in exp_sizes:
            self.ok(len(reg_sets.get(m, set())) == n_exp, "MODULE_SIZE_MISMATCH", f"AF1 {m} expected {n_exp} symbols")
        self.ok(reg_sets["mTORC1_MetabCore"] == (reg_sets["mTOR_Glyco5"] | reg_sets["mTOR_Lipo8"]),
                "MODULE_SUBARM_UNION", "mTORC1_MetabCore != mTOR_Glyco5 | mTOR_Lipo8")

        # Automatic Tier-3 myeloid classifier intersection checks (NC15)
        auto_mye_list = extract_r_c_vector(c2, "mye_g")
        auto_mye = set(auto_mye_list)
        self.ok(len(auto_mye_list) == 8 and len(auto_mye) == 8, "NC15_CLASSIFIER_K_OVERLAP",
                f"scripts/02 mye_g must have 8 unique genes, got {auto_mye_list}")
        self.ok(len(reg_sets["Mtx_Mac"] & auto_mye) == 0, "NC15_CLASSIFIER_K_OVERLAP",
                f"Mtx_Mac must share 0/8 genes with scripts/02 mye_g, got {reg_sets['Mtx_Mac'] & auto_mye}")
        self.ok(reg_sets["Mac_Marker"] & auto_mye == {"CD68", "CSF1R", "C1QA", "C1QB"},
                "NC15_CLASSIFIER_K_OVERLAP",
                f"Mac_Marker (K) must share exact 4/8 genes (CD68,CSF1R,C1QA,C1QB) with scripts/02 mye_g, got {sorted(reg_sets['Mac_Marker'] & auto_mye)} ({len(reg_sets['Mac_Marker'] & auto_mye)}/8)")

        five_inf = set(extract_r_c_vector(c4, "five_inf"))
        self.ok(len(five_inf) == 5 and reg_sets["Mtx_Mac"] >= five_inf and len(reg_sets["Mtx_Mac"] - five_inf) == 41,
                "MODULE_M41_MISMATCH", f"M41 five_inf mismatch: {five_inf}")

        # Parse EN/ZH Markdown AND EN/ZH DOCX XML for equations, K, Epi_Marker, A, M41, and 4/8 classifier claim
        exp_eq = [
            "D=A-M,H=A-K",
            "Dcross=AEpi-MMyeloid,Hcross=AEpi-KMyeloid",
            "R(S)=exp[(βX,OS-βS,OS)-(βX,PFI-βS,PFI)]",
        ]
        sym_pat = re.compile(r"\b[A-Z][A-Z0-9]{1,9}\b")

        for lang in ("EN", "ZH"):
            stem = "Manuscript_Human_Genomics" + ("_ZH" if lang == "ZH" else "")
            for ext in ("md", "docx"):
                fp = os.path.join(self.root, "submission_Human_Genomics", f"{stem}.{ext}")
                if not os.path.isfile(fp):
                    continue
                label = f"{lang}_{ext}"
                if ext == "docx":
                    with zipfile.ZipFile(fp, "r") as zf:
                        doc = ET.fromstring(zf.read("word/document.xml"))
                    lines = ["".join(p.itertext()) for p in doc.iter(f"{{{W_NS}}}p")]
                    formulas = ["".join("".join(p.itertext()).split()) for p in doc.iter(f"{{{M_NS}}}oMath")]
                else:
                    raw_txt = open(fp, "r", encoding="utf-8").read().replace("`", "").replace("*", "")
                    lines = raw_txt.splitlines()
                    formulas = [
                        "".join(
                            ln.replace("$", "").replace("_", "").replace("{", "").replace("}", "")
                            .replace(r"\qquad", "").replace(r"\beta", "β").replace(r"\exp", "exp").split()
                        )
                        for ln in lines if ln.strip().startswith("D ") or ln.strip().startswith("D_") or ln.strip().startswith("R(") or "equiv A - M" in ln
                    ]
                    if len(formulas) != 3:
                        raw_md_lines = open(fp, "r", encoding="utf-8").read().splitlines()
                        formulas = [
                            "".join(
                                ln.replace("$", "").replace("_", "").replace("{", "").replace("}", "")
                                .replace(r"\qquad", "").replace(r"\beta", "β").replace(r"\exp", "exp")
                                .replace(r"\equiv", "=").replace("≡", "=").replace("−", "-").split()
                            )
                            for ln in raw_md_lines if ln.startswith("$$")
                        ]
                norm_formulas = [f.replace("≡", "=").replace("−", "-") for f in formulas]
                self.ok(norm_formulas == exp_eq, "FORMULA_IDENTITY_MISMATCH",
                        f"{label} 3 display equations mismatch: got {norm_formulas}, expected {exp_eq}")

                def_lines = [(idx, ln) for idx, ln in enumerate(lines, 1) if "Mac_Marker" in ln and "Epi_Marker" in ln and "Prolif_Core" in ln]
                self.ok(len(def_lines) == 1, "NC13_K_SYMBOL_MISMATCH", f"{label} missing score-definition paragraph")
                if def_lines:
                    lno, dtxt = def_lines[0]
                    k_seg = dtxt.split("Mac_Marker", 1)[1].split("Epi_Marker", 1)[0]
                    k_syms = sym_pat.findall(k_seg)
                    self.ok(
                        len(k_syms) == 13 and len(set(k_syms)) == 13 and set(k_syms) == reg_sets["Mac_Marker"],
                        "NC13_K_SYMBOL_MISMATCH",
                        f"{label}:{lno} printed K (Mac_Marker) mismatch vs frozen AF1: printed_only={sorted(set(k_syms)-reg_sets['Mac_Marker'])}, missing={sorted(reg_sets['Mac_Marker']-set(k_syms))}",
                    )
                    # Only check printed-K vs classifier overlap separately when K itself matched frozen K, OR under NC15 when classifier/prose claim changes
                    if set(k_syms) == reg_sets["Mac_Marker"]:
                        self.ok(
                            len(set(k_syms) & auto_mye) == 4,
                            "NC15_CLASSIFIER_K_OVERLAP",
                            f"{label}:{lno} printed K overlap with scripts/02 mye_g expected 4/8, got {len(set(k_syms) & auto_mye)}/8",
                        )

                    if lang == "EN":
                        epi_seg = dtxt.split("Epi_Marker", 1)[1].split("CAF_Marker", 1)[0]
                        epi_syms = sym_pat.findall(epi_seg)
                        self.ok(
                            len(epi_syms) == 8 and len(set(epi_syms)) == 8 and set(epi_syms) == reg_sets["Epi_Marker"],
                            "NC14_EPI_MARKER_KRT14",
                            f"{label}:{lno} printed Epi_Marker mismatch vs frozen AF1: printed_only={sorted(set(epi_syms)-reg_sets['Epi_Marker'])}, missing={sorted(reg_sets['Epi_Marker']-set(epi_syms))}",
                        )
                        if "PKM:" in dtxt and "), split" in dtxt:
                            a_seg = dtxt.split("PKM:", 1)[1].split("), split", 1)[0]
                            a_syms = sym_pat.findall("PKM " + a_seg)
                            self.ok(set(a_syms) == reg_sets["mTORC1_MetabCore"], "MODULE_REGISTRY_MISMATCH",
                                    f"{label}:{lno} printed mTORC1_MetabCore mismatch: {a_syms}")

                full_joined = "\n".join(lines)
                if lang == "EN":
                    self.ok(
                        "four of the eight myeloid markers overlapped with K" in full_joined and len(reg_sets["Mac_Marker"] & auto_mye) == 4,
                        "NC15_CLASSIFIER_K_OVERLAP",
                        f"{label} Tier-3 classifier overlap prose ('four of the eight myeloid markers overlapped with K') disagrees with actual overlap {len(reg_sets['Mac_Marker'] & auto_mye)}/8",
                    )
                else:
                    self.ok(
                        "重叠 4 个" in full_joined and len(reg_sets["Mac_Marker"] & auto_mye) == 4,
                        "NC15_CLASSIFIER_K_OVERLAP",
                        f"{label} Tier-3 classifier overlap prose ('重叠 4 个') disagrees with actual overlap {len(reg_sets['Mac_Marker'] & auto_mye)}/8",
                    )

                for j_idx, ln in enumerate(lines, 1):
                    if "NLRP3" in ln and "CCL3" in ln:
                        sub_s = ln[ln.index("CCL3"):ln.index("NLRP3") + 5]
                        m41_syms = set(sym_pat.findall(sub_s))
                        self.ok(m41_syms == five_inf, "MODULE_M41_MISMATCH", f"{label}:{j_idx} M41 deleted 5 genes mismatch: {m41_syms}")

    # --------------------------------------------------------------------------
    # Mode 3: full-delivery
    # --------------------------------------------------------------------------
    def _read_docx_text(self, rel_path: str) -> str:
        fp = os.path.join(self.root, rel_path)
        if not os.path.isfile(fp):
            return ""
        with zipfile.ZipFile(fp, "r") as zf:
            root = ET.fromstring(zf.read("word/document.xml"))
        return "\n".join("".join(t.text or "" for t in p.findall(f".//{{{W_NS}}}t")) for p in root.findall(f".//{{{W_NS}}}p"))

    def _verify_docx(self, rel_path: str, expect_omml: bool, check_en_abstract_limit: bool = False) -> None:
        fp = self.check_file(rel_path, tag="DOCX_MISSING", min_bytes=5000)
        if not os.path.isfile(fp):
            return
        with zipfile.ZipFile(fp, "r") as zf:
            self.ok(zf.testzip() is None, "DOCX_CRC_FAIL", f"CRC failure in {rel_path}")
            doc_xml = zf.read("word/document.xml")
            footer_ok = any("PAGE" in zf.read(nm).decode("utf-8", errors="ignore") for nm in zf.namelist() if "footer" in nm)
            self.ok(footer_ok, "DOCX_FOOTER_MISSING", f"PAGE footer missing in {rel_path}")
        root = ET.fromstring(doc_xml)
        self.ok(len(root.findall(f".//{{{W_NS}}}lnNumType")) >= 1, "DOCX_LINENUM_MISSING", f"Continuous line numbers missing in {rel_path}")
        w_txt = "".join(t.text or "" for t in root.findall(f".//{{{W_NS}}}t"))
        m_txt = "".join(t.text or "" for t in root.findall(f".//{{{M_NS}}}t"))
        for lbl, txt in (("w:t", w_txt), ("m:t", m_txt)):
            self.ok("`" not in txt, "NC8_DOCX_BACKTICK_LEAK", f"Backtick leaked into <{lbl}> of {rel_path}")
            self.ok("$$" not in txt and "\\" not in txt and "^" not in txt and "_{" not in txt and "$" not in txt,
                    "DOCX_RAW_MATH_LEAK", f"Raw LaTeX/escape syntax leaked into <{lbl}> of {rel_path}")
        for tb in root.findall(f".//{{{W_NS}}}tbl"):
            trs = tb.findall(f"./{{{W_NS}}}tr")
            cols = {len(tr.findall(f"./{{{W_NS}}}tc")) for tr in trs}
            self.ok(len(cols) == 1, "DOCX_TABLE_MISALIGN", f"Unequal column counts {cols} in {rel_path}")
        if expect_omml:
            n_omml = len(root.findall(f".//{{{M_NS}}}oMath"))
            self.ok(n_omml == 3, "DOCX_OMML_MISSING", f"Expected exact 3 OMML <m:oMath> equations in {rel_path}, got {n_omml}")
        if check_en_abstract_limit:
            n_abs = count_docx_abstract_words(root)
            self.ok(150 <= n_abs <= 350, "NC12_ABSTRACT_WORD_LIMIT",
                    f"English DOCX Abstract word count {n_abs} outside [150, 350] limit")

    def verify_full_delivery(self) -> None:
        self.verify_post_production()

        en_md = self.check_file("submission_Human_Genomics/Manuscript_Human_Genomics.md", tag="MD_MISSING", min_bytes=15000)
        zh_md = self.check_file("submission_Human_Genomics/Manuscript_Human_Genomics_ZH.md", tag="MD_MISSING", min_bytes=12000)
        cl_md = self.check_file("submission_Human_Genomics/Cover_Letter_Human_Genomics.md", tag="MD_MISSING", min_bytes=2500)

        self._verify_docx("submission_Human_Genomics/Manuscript_Human_Genomics.docx", expect_omml=True, check_en_abstract_limit=True)
        self._verify_docx("submission_Human_Genomics/Manuscript_Human_Genomics_ZH.docx", expect_omml=True)
        self._verify_docx("submission_Human_Genomics/Cover_Letter_Human_Genomics.docx", expect_omml=False)

        # Run full 67-check automated module/formula/overlap identity parser (B01: NC13, NC14, NC15)
        self._verify_module_and_formula_identity()

        for p_md, exp_cnt in ((en_md, 10), (zh_md, 10), (cl_md, 3)):
            if os.path.isfile(p_md):
                txt = open(p_md, "r", encoding="utf-8").read()
                got_cnt = txt.count("[AUTHOR_INPUT_NEEDED")
                self.ok(got_cnt == exp_cnt, "AUTHOR_PLACEHOLDER_COUNT",
                        f"{os.path.basename(p_md)} expected {exp_cnt} [AUTHOR_INPUT_NEEDED] tags, got {got_cnt}")
        for rel_dx, exp_cnt in (
            ("submission_Human_Genomics/Manuscript_Human_Genomics.docx", 10),
            ("submission_Human_Genomics/Manuscript_Human_Genomics_ZH.docx", 10),
            ("submission_Human_Genomics/Cover_Letter_Human_Genomics.docx", 3),
        ):
            dtxt = self._read_docx_text(rel_dx)
            if dtxt:
                self.ok(dtxt.count("[AUTHOR_INPUT_NEEDED") == exp_cnt, "AUTHOR_PLACEHOLDER_COUNT",
                        f"{rel_dx} expected {exp_cnt} [AUTHOR_INPUT_NEEDED] tags")

        en_txt = open(en_md, "r", encoding="utf-8").read() if os.path.isfile(en_md) else ""
        zh_txt = open(zh_md, "r", encoding="utf-8").read() if os.path.isfile(zh_md) else ""
        cl_txt = open(cl_md, "r", encoding="utf-8").read() if os.path.isfile(cl_md) else ""
        en_dx_txt = self._read_docx_text("submission_Human_Genomics/Manuscript_Human_Genomics.docx")
        zh_dx_txt = self._read_docx_text("submission_Human_Genomics/Manuscript_Human_Genomics_ZH.docx")
        cl_dx_txt = self._read_docx_text("submission_Human_Genomics/Cover_Letter_Human_Genomics.docx")

        # B02 (NC16): Never conflate 2,493-set empirical q37 with 127-set bootstrap interval crossing zero
        for doc_lbl, txt in (("EN_md", en_txt), ("EN_docx", en_dx_txt), ("CL_md", cl_txt), ("CL_docx", cl_dx_txt)):
            if not txt:
                continue
            plain = txt.replace("`", "")
            self.ok(
                "crossing zero on" not in plain and "crosses zero on two others" not in plain,
                "NC16_M2_2493_127_CONFLATION",
                f"{doc_lbl} conflates 2,493-set q37 test with interval crossing zero",
            )
            # Also ensure no single sentence combines 2,493/q37 directly with 'included zero' or 'cross' zero
            for sent in re.split(r"(?<=[.!?])\s+", plain):
                if ("2,493" in sent or "q37" in sent) and ("included zero" in sent or "crossing zero" in sent or "crosses zero" in sent):
                    self.ok(False, "NC16_M2_2493_127_CONFLATION",
                            f"{doc_lbl} mixes 2,493/q37 and zero-crossing interval in same sentence: {sent}")
        for doc_lbl, txt in (("EN_md", en_txt), ("EN_docx", en_dx_txt)):
            if txt:
                plain = txt.replace("`", "")
                self.ok(
                    "mean of 127 matched sets" in plain and "0.184 for CIBERSORT and 0.718 for xCell" in plain,
                    "NC16_M2_2493_127_CONFLATION",
                    f"{doc_lbl} Discussion must separately report q37 (0.184/0.718 vs 2,493 sets) and 127-set interval inclusion of zero",
                )

        # B03 (NC17 & NC18): Separate 64 analyzed samples (44-45 donors) from additional atlas-only donor 321,
        # and ensure Table 1 GSE297041 row reports 17 analyzed + 1 atlas-only visits (not study-wide 64+1)
        forbidden_321_mix = [
            "atlas-only sample across 44–45 donors",
            "1 atlas-only sample)",
            "另加 1 份无基线仅作图谱展示的样本，涉及 44–45 位供者",
        ]
        for doc_lbl, txt in (("EN_md", en_txt), ("EN_docx", en_dx_txt), ("ZH_md", zh_txt), ("ZH_docx", zh_dx_txt), ("CL_md", cl_txt), ("CL_docx", cl_dx_txt)):
            if not txt:
                continue
            plain = txt.replace("`", "")
            for bad in forbidden_321_mix:
                self.ok(bad not in plain, "NC17_DONOR_321_DENOMINATOR_MIX",
                        f"{doc_lbl} pools atlas-only donor 321 into 44–45 analyzed donor denominator: '{bad}'")
        for doc_lbl, txt in (("EN_md", en_txt), ("EN_docx", en_dx_txt)):
            if txt:
                plain = txt.replace("`", "")
                self.ok(
                    "64 analyzed samples from 44–45 donors, plus one atlas-only sample from an additional donor" in plain
                    and "excluding atlas-only donor 321" in plain,
                    "NC17_DONOR_321_DENOMINATOR_MIX",
                    f"{doc_lbl} must explicitly separate 44–45 analyzed donors (64 samples) from additional atlas-only donor 321",
                )
        for doc_lbl, txt in (("ZH_md", zh_txt), ("ZH_docx", zh_dx_txt)):
            if txt:
                plain = txt.replace("`", "")
                self.ok(
                    "44–45 位供者提供 64 份分析样本，另有 1 位无基线访视的供者提供 1 份仅作图谱展示的样本" in plain,
                    "NC17_DONOR_321_DENOMINATOR_MIX",
                    f"{doc_lbl} must separate 44–45 analyzed donors from additional atlas-only donor 321",
                )
        for doc_lbl, txt in (("CL_md", cl_txt), ("CL_docx", cl_dx_txt)):
            if txt:
                plain = txt.replace("`", "")
                self.ok(
                    "64 single-cell RNA-seq samples from 44–45 analyzed donors plus one atlas-only sample from an additional donor" in plain,
                    "NC17_DONOR_321_DENOMINATOR_MIX",
                    f"{doc_lbl} Cover Letter must separate 44–45 analyzed donors from additional atlas-only donor 321",
                )

        # NC18: Check Table 1 GSE297041 single-cohort row specifically
        for ln in en_txt.splitlines():
            if "GSE297041" in ln and "351" in ln and "|" in ln:
                plain_ln = ln.replace("`", "")
                self.ok(
                    "17 analyzed visits and 1 atlas-only visit from donor 321" in plain_ln and "64 analyzed" not in plain_ln,
                    "NC18_GSE297041_SINGLE_COHORT_64PLUS1",
                    f"EN Table 1 GSE297041 row must report 17+1 cohort visits (not study-wide 64+1): {plain_ln}",
                )
        for ln in zh_txt.splitlines():
            if "GSE297041" in ln and "351" in ln and "|" in ln:
                plain_ln = ln.replace("`", "")
                self.ok(
                    "17 次分析访视" in plain_ln and "64 分析样本" not in plain_ln,
                    "NC18_GSE297041_SINGLE_COHORT_64PLUS1",
                    f"ZH Table 1 GSE297041 row must report 17+1 cohort visits (not study-wide 64+1): {plain_ln}",
                )
        if en_dx_txt:
            self.ok("17 analyzed visits and 1 atlas-only visit from donor 321" in en_dx_txt and "64 analyzed + 1 atlas-only sample 321" not in en_dx_txt,
                    "NC18_GSE297041_SINGLE_COHORT_64PLUS1", "EN DOCX Table 1 GSE297041 row visit count mismatch")
        if zh_dx_txt:
            self.ok("17 次分析访视及供者 321 仅作图谱展示的 1 次访视" in zh_dx_txt and "64 分析样本 + 1 图谱样本 321" not in zh_dx_txt,
                    "NC18_GSE297041_SINGLE_COHORT_64PLUS1", "ZH DOCX Table 1 GSE297041 row visit count mismatch")

        # B04 (NC19): Manuscript promise on AF3 exact q24 scope must match AF3's actual 48 archived values
        af3_p = os.path.join(self.root, "submission_Human_Genomics/Additional_files/Additional_file_3_scRNA_and_GeoMx_Segregation.csv")
        actual_af3_exact_cnt = 0
        if os.path.isfile(af3_p):
            with open(af3_p, "r", encoding="utf-8-sig") as fh:
                for r in csv.DictReader(fh):
                    if r.get("table_section") == "scRNA_Stage_Trends":
                        nt = r.get("method_and_multiplicity_notes", "")
                        for fam in ("OM13", "OM10"):
                            m_q = re.search(rf"exact_perm_BH_q24_{fam}=([0-9.]+|NA)", nt)
                            if m_q and m_q.group(1) != "NA":
                                actual_af3_exact_cnt += 1
        for doc_lbl, txt in (("EN_md", en_txt), ("EN_docx", en_dx_txt)):
            if txt:
                plain = txt.replace("`", "")
                self.ok(
                    "all 48 family-specific q24 values" in plain and actual_af3_exact_cnt == 48,
                    "NC19_AF3_EXACT_Q24_ARCHIVE_SCOPE",
                    f"{doc_lbl} AF3 exact q24 archive scope mismatch (actual_af3_exact_cnt={actual_af3_exact_cnt})",
                )
        for doc_lbl, txt in (("ZH_md", zh_txt), ("ZH_docx", zh_dx_txt)):
            if txt:
                plain = txt.replace("`", "")
                self.ok(
                    "48 个分族校正值" in plain and actual_af3_exact_cnt == 48,
                    "NC19_AF3_EXACT_Q24_ARCHIVE_SCOPE",
                    f"{doc_lbl} AF3 exact q24 archive scope mismatch (actual_af3_exact_cnt={actual_af3_exact_cnt})",
                )

        # R8-18 (NC20): Contextual verification of 857890 (h = 0.504) alongside preserved direct within-patient HC3 P = 0.505
        p_loo = os.path.join(self.root, "results/03_gse297038_all12_loo_and_convex_hull.tsv")
        p_reg = os.path.join(self.root, "results/03_gse297038_change_score_regressions.tsv")
        if os.path.isfile(p_loo) and os.path.isfile(p_reg):
            r_857 = [r for r in read_tsv(p_loo) if r.get("scale_mode") == "SD24" and "857890" in r.get("omitted_case", "")]
            r_dir = [r for r in read_tsv(p_reg) if r.get("model_formula") == "Delta_D_minus_MeanNN1000 ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker"]
            exp_h_str = f"{float(r_857[0]['orig_hat_h']):.3f}" if r_857 else "0.504"
            exp_p_str = f"{float(r_dir[0]['hc3_t_p_twosided']):.3f}" if r_dir else "0.505"
            for doc_lbl, txt in (("EN_md", en_txt), ("EN_docx", en_dx_txt)):
                if not txt:
                    continue
                plain = txt.replace("`", "")
                m_h = re.search(r"857890\s*\(\s*h\s*=\s*([0-9.]+)\s*\)", plain)
                m_p = re.search(r"\+0\.106,\s*HC3\s*95%\s*CI\s*−0\.240\s*to\s*\+0\.453,\s*P\s*=\s*([0-9.]+)", plain)
                self.ok(
                    m_h is not None and m_h.group(1) == exp_h_str,
                    "NC20_HAT_857890_ROUNDING_0505",
                    f"{doc_lbl} 857890 hat value must be {exp_h_str} (from 0.5044974), got {m_h.group(1) if m_h else 'MISSING'}",
                )
                self.ok(
                    m_p is not None and m_p.group(1) == exp_p_str,
                    "NC20_HAT_857890_ROUNDING_0505",
                    f"{doc_lbl} direct within-patient HC3 P must remain {exp_p_str}, got {m_p.group(1) if m_p else 'MISSING'}",
                )

        # General manuscript alignment & forbidden stale tokens
        if en_txt:
            required_checks = [
                ("−0.622 to −0.533", "BMDM K Welch 95% CI -0.622 to -0.533"),
                ("8.20e-07", "BMDM K Welch P = 8.20e-07"),
                ("1,000` unique molecular identifiers", "Tier 3 QC UMI >= 1,000"),
                ("300–6,000", "Tier 3 QC 300-6,000 genes"),
                ("20%` mitochondrial", "Tier 3 QC <= 20% mitochondrial"),
                ("16,800", "Unified 14-cancer 16,800 shared genes"),
                ("8.2%`, `36.4%` and `36.5%", "Combined myeloid+neutrophil 8.2%, 36.4% and 36.5% in Fig. 3 legend"),
                ("1,035–5,461", "Excluded 5 longitudinal donors 1,035-5,461 myeloid cells"),
                ("0.0938", "Latest 7-donor D_cross q6 = 0.0938"),
                ("83.0", "5y IPCW-RMST OS Kish ESS 83.0"),
                ("75.5", "5y IPCW-RMST PFI Kish ESS 75.5"),
                ("2,493", "100,000-draw strict matching 2,493 sets"),
                ("630.55", "OS 13-slope AIC for A (630.55)"),
                ("633.45", "OS 13-slope AIC for D (633.45)"),
                ("0.0766", "Exact standardized Wald constraint P = 0.0766"),
                ("0.999", "Same-patient R(D)/R(A) = 0.999"),
                ("run_all_R10.sh", "Updated AF7 runner filename run_all_R10.sh"),
            ]
            for tok, desc in required_checks:
                self.ok(tok in en_txt, "MANUSCRIPT_STAT_ALIGN", f"English manuscript missing {desc} ('{tok}')")
            forbidden_stale = [
                ("−0.72 to −0.44", "Stale R8 K CI"),
                ("−0.715 to −0.440", "Stale R8 K CI"),
                ("112–2,243", "Stale R8 excluded-donor myeloid cell range"),
                ("82.4", "Stale R8 shifted 5y IPCW-RMST ESS 82.4"),
                ("4.65e-04", "Retracted legacy NonISR40 Hallmark P = 4.65e-04"),
                ("interior high-leverage pair `857890`", "Stale R8 'interior' label on hull vertex 857890"),
                ("fully accounted", "Overstated equivalence claim"),
                ("governed predominantly", "Overstated dominance claim"),
                ("amplified by stromal infiltration", "Unsupported GeoMx cross-stratum claim"),
                ("during tumor regression", "Unsupported tumor-regression inference"),
                ("indicating subcluster turnover", "Overstated deterministic turnover inference"),
                ("run_all_R9.sh", "Stale R9 runner filename in R10 manuscript"),
            ]
            for bad_tok, desc in forbidden_stale:
                self.ok(bad_tok not in en_txt, "MANUSCRIPT_STALE_CLAIM", f"English manuscript still contains {desc}: '{bad_tok}'")
        if zh_txt:
            self.ok("HPV 型别、整合状态和肿瘤分化程度" in zh_txt, "MANUSCRIPT_STAT_ALIGN", "ZH Limitations must include HPV 整合状态")
            self.ok("run_all_R9.sh" not in zh_txt, "MANUSCRIPT_STALE_CLAIM", "ZH manuscript still references run_all_R9.sh")

        for iv in (
            "independent_validation/iv00_round10_closure_verification_R10.R",
            "independent_validation/iv00_round9_first_principles_verification_R10.R",
            "independent_validation/iv01_clinical_denominators_D_vs_A_and_RoR_R10.R",
            "independent_validation/iv02_ipw_cv_rmst_and_external_cohorts_R10.R",
            "independent_validation/iv03_scrna_3tier_harm_and_spatial_normal_vs_tumor_R10.R",
            "independent_validation/iv04_longitudinal_subcluster_and_synthbulk_R10.R",
            "independent_validation/iv05_bmdm_ora_gating_and_all12_leverage_R10.R",
            "independent_validation/iv06_myeloid_100k_strict_purity_and_3q_R10.R",
        ):
            self.check_file(iv, tag="IV_MISSING")

        req_audits = [
            review_readme(self.root),
            "Figures_R8_vs_R9_Visual_Comparison.html",
            "Combined_Figures_Overview_R10.pdf",
            "audit_reports/01_Round10_Full_46Item_Adjudication_Ledger.tsv",
            "audit_reports/01_Round10_Point_by_Point_Audit_and_Closure_R10.md",
            "audit_reports/02_B01_B04_Mandatory_Closure_and_Patch_Verification_R10.md",
            "audit_reports/03_R9_to_R10_Whitelist_Diff_and_Regression_Table.tsv",
            "audit_reports/03_R9_to_R10_Diff_and_Regression_Audit_R10.md",
            "audit_reports/04_All_Figures_R9_vs_R10_SHA256_Freeze_Table.tsv",
            "audit_reports/04_Scientific_Results_and_All_Figures_Byte_Freeze_Proof_R10.md",
            "audit_reports/05_Author_Metadata_Checklist_and_Submission_Readiness_R10.md",
            "audit_reports/06_AF7_Cold_Start_DOCX_Parity_and_22_Negative_Controls_R10.md",
        ]
        for ra in req_audits:
            self.check_file(ra, tag="AUDIT_MISSING")

        # R8-12 (NC21): Verify homoscedastic 8-df CI in Audit 02 & Ledger matches 01_bmdm_2x2_permutation_and_welch.tsv
        aud02_p = os.path.join(self.root, "audit_reports/02_B01_B04_Mandatory_Closure_and_Patch_Verification_R10.md")
        p_bmdm_w = os.path.join(self.root, "results/01_bmdm_2x2_permutation_and_welch.tsv")
        if os.path.isfile(aud02_p) and os.path.isfile(p_bmdm_w):
            kr = [r for r in read_tsv(p_bmdm_w) if r.get("module") == "Mac_Marker"][0]
            true_lo, true_hi = float(kr["ci_df8_low"]), float(kr["ci_df8_high"])
            a2_txt = open(aud02_p, "r", encoding="utf-8").read().replace("−", "-")
            m_df8 = re.search(r"HOMOSCEDASTIC_8DF_CI:\s*\[\s*(-?[0-9.]+)\s*,\s*(-?[0-9.]+)\s*\]", a2_txt)
            self.ok(
                m_df8 is not None
                and abs(float(m_df8.group(1)) - true_lo) < 1e-5
                and abs(float(m_df8.group(2)) - true_hi) < 1e-5,
                "NC21_AUDIT_8DF_CI_MISMATCH",
                f"Audit 02 homoscedastic 8-df CI disagrees with 01_bmdm_2x2_permutation_and_welch.tsv [{true_lo:.6f}, {true_hi:.6f}]: got {m_df8.groups() if m_df8 else 'MISSING'}",
            )

        # Ledger 46-key & summary count check (NC07)
        ledger_p = os.path.join(self.root, "audit_reports/01_Round10_Full_46Item_Adjudication_Ledger.tsv")
        adj_md_p = os.path.join(self.root, "audit_reports/01_Round10_Point_by_Point_Audit_and_Closure_R10.md")
        if os.path.isfile(ledger_p) and os.path.isfile(adj_md_p):
            lrows = read_tsv(ledger_p)
            exp_ids = [f"R8-{i:02d}" for i in range(1, 47)]
            got_ids = [r.get("item_id", "") for r in lrows]
            self.ok(got_ids == exp_ids, "LEDGER_KEY_SET", f"Ledger must contain ordered R8-01..R8-46 (46 rows), got {len(got_ids)}")
            valid_verdicts = {"AGREE", "PARTIALLY_AGREE", "DISAGREE", "INDETERMINATE"}
            counts = {v: 0 for v in valid_verdicts}
            for idx, r in enumerate(lrows, 1):
                v = r.get("r10_verdict", "")
                self.ok(v in valid_verdicts, "LEDGER_VERDICT_INVALID", f"Ledger row {idx} invalid r10_verdict '{v}'")
                if v in counts:
                    counts[v] += 1
                for ck in r.keys():
                    self.ok(bool(r.get(ck, "").strip()), "LEDGER_EMPTY_FIELD", f"Ledger row {idx} empty {ck}")
                if r.get("item_id") == "R8-28":
                    self.ok("-1.1894" in r.get("verified_values_and_r10_action", "").replace("−", "-") and "-1.1895" not in r.get("verified_values_and_r10_action", "").replace("−", "-"),
                            "LEDGER_ROUNDING_MISMATCH", "Ledger R8-28 4-decimal bound must be -1.1894 (not -1.1895)")

            md_txt = open(adj_md_p, "r", encoding="utf-8").read()
            m_json = re.search(r"<!--\s*VERDICT_COUNTS_JSON:\s*(\{.*?\})\s*-->", md_txt)
            self.ok(m_json is not None, "NC7_LEDGER_COUNT_MISMATCH", "Missing VERDICT_COUNTS_JSON tag in Audit 01")
            if m_json:
                md_counts = json.loads(m_json.group(1))
                for v in valid_verdicts:
                    self.ok(int(md_counts.get(v, -1)) == counts[v], "NC7_LEDGER_COUNT_MISMATCH",
                            f"Verdict JSON mismatch for {v}: md={md_counts.get(v)} vs ledger={counts[v]}")
                self.ok(int(md_counts.get("TOTAL", -1)) == len(lrows), "NC7_LEDGER_COUNT_MISMATCH", "Verdict JSON TOTAL mismatch")
            for v in valid_verdicts:
                pat = rf"\|\s*`?{v}`?\s*\|\s*(\d+)\s*\|"
                m_row = re.search(pat, md_txt)
                self.ok(m_row is not None and int(m_row.group(1)) == counts[v], "NC7_LEDGER_COUNT_MISMATCH",
                        f"Visible Markdown table count mismatch for {v}: expected {counts[v]}")


def copy_clean_tree_for_selftest(src_root: str, dst_root: str) -> None:
    keep_top_files = [
        "run_all_R10.sh",
        "README_REPRODUCIBILITY.md",
        "verify_package_integrity_R10.py",
        review_readme(src_root),
        "Figures_R8_vs_R9_Visual_Comparison.html",
        "Combined_Figures_Overview_R10.pdf",
    ]
    keep_dirs = [
        "scripts",
        "ref_data",
        "results",
        "figures",
        "submission_Human_Genomics",
        "independent_validation",
        "audit_reports",
    ]
    os.makedirs(dst_root, exist_ok=True)
    for f in keep_top_files:
        sp = os.path.join(src_root, f)
        if os.path.isfile(sp):
            shutil.copy2(sp, os.path.join(dst_root, f))
    for d in keep_dirs:
        sd = os.path.join(src_root, d)
        if not os.path.isdir(sd):
            continue
        for dirpath, dirnames, filenames in os.walk(sd):
            dirnames[:] = [x for x in dirnames if not x.startswith(".") and x != "__pycache__"]
            rel = os.path.relpath(dirpath, src_root)
            td = os.path.join(dst_root, rel)
            os.makedirs(td, exist_ok=True)
            for fn in filenames:
                if fn.startswith("._") or fn == ".DS_Store" or fn.endswith(".pyc"):
                    continue
                shutil.copy2(os.path.join(dirpath, fn), os.path.join(td, fn))


def run_negative_control_selftests(src_root: str, report_json_path: str = None) -> int:
    tmpdir = tempfile.mkdtemp(prefix="r10_negctrl_")
    results = []
    try:
        copy_clean_tree_for_selftest(src_root, tmpdir)
        base_v = Verifier(tmpdir)
        base_v.verify_full_delivery()
        if base_v.fails:
            print("[FATAL] Baseline full-delivery check failed before negative controls:", file=sys.stderr)
            for f in base_v.fails:
                print("  " + f, file=sys.stderr)
            return 2

        def test_mutation(name: str, expected_tag: str, target_rel: str, mutator_fn) -> None:
            tp = os.path.join(tmpdir, target_rel)
            with open(tp, "rb") as fh:
                backup = fh.read()
            try:
                mutator_fn(tp, backup)
                v = Verifier(tmpdir)
                v.verify_full_delivery()
                matched = [f for f in v.fails if f"[{expected_tag}]" in f]
                other = [f for f in v.fails if f"[{expected_tag}]" not in f]
                passed = len(matched) >= 1 and len(other) == 0
                results.append({
                    "control_id": name,
                    "expected_tag": expected_tag,
                    "target_file": target_rel,
                    "detected": passed,
                    "n_target_failures": len(matched),
                    "n_unrelated_failures": len(other),
                    "sample_message": matched[0] if matched else (other[0] if other else "NO_FAILURE_TRIGGERED"),
                })
            finally:
                with open(tp, "wb") as fh:
                    fh.write(backup)

        # --- Preserved R9 Negative Controls NC01..NC12 ---
        test_mutation(
            "NC01_Missing_SamePatient_RoR_Table",
            "NC1_MISSING_TABLE",
            "results/04_tcga_same_patient_RoR_D_vs_A.tsv",
            lambda tp, _: os.remove(tp),
        )

        test_mutation(
            "NC02_Mutate_Joint13_Denominator_283_to_289",
            "NC2_WRONG_DENOMINATOR",
            "results/04_cox_A_M_D_AM_direct_comparison.tsv",
            lambda tp, raw: open(tp, "w", encoding="utf-8").write(raw.decode("utf-8").replace("\t283\t67\t13\t", "\t289\t67\t13\t", 1)),
        )

        f3_prod_tmp = os.path.join(tmpdir, "figures/Fig3.pdf")
        f3_prod_bak = open(f3_prod_tmp, "rb").read()
        try:
            def mut_old_fig(tp, _):
                open(f3_prod_tmp, "wb").write(OLD_FIG_SENTINEL_BYTES)
                open(tp, "wb").write(OLD_FIG_SENTINEL_BYTES)
            test_mutation(
                "NC03_Old_R7_or_R8_Figure_Regression",
                "NC3_OLD_FIG_REGRESSION",
                "submission_Human_Genomics/Figures/Fig3.pdf",
                mut_old_fig,
            )
        finally:
            open(f3_prod_tmp, "wb").write(f3_prod_bak)

        test_mutation(
            "NC04_Tamper_Frozen_Fig4_PDF",
            "NC4_FROZEN_ASSET_TAMPER",
            "submission_Human_Genomics/Figures/Fig4.pdf",
            lambda tp, raw: open(tp, "wb").write(raw[:-1] + (b"X" if raw[-1:] != b"X" else b"Y")),
        )

        def mut_q4(tp, raw):
            out = []
            for ln in raw.decode("utf-8").splitlines(True):
                if "NN20_1000_Raw302" in ln and "Macrophage M2_QUANTISEQ" in ln:
                    p = ln.rstrip("\n").split("\t")
                    p[-1] = "0.039000"
                    ln = "\t".join(p) + "\n"
                out.append(ln)
            open(tp, "w", encoding="utf-8").writelines(out)
        test_mutation(
            "NC05_Wrong_ValidRange_QUANTISEQ_q4",
            "NC5_WRONG_Q4_VALUE",
            "results/04_tcga_m2_purity_and_100k_strict.tsv",
            mut_q4,
        )

        def mut_af5(tp, raw):
            rows = list(csv.reader(raw.decode("utf-8-sig").splitlines()))
            hdr = rows[0]
            si, pi = hdr.index("table_section"), hdr.index("p_nominal")
            for r in rows[1:]:
                if r[si] == "Longitudinal_Comparators_1000":
                    r[pi] = "0.841"
                    break
            with open(tp, "w", encoding="utf-8", newline="") as fh:
                csv.writer(fh).writerows(rows)
        test_mutation(
            "NC06_AF5_Comparator_Fraction_in_p_nominal",
            "NC6_AF5_P_NOMINAL_LEAK",
            "submission_Human_Genomics/Additional_files/Additional_file_5_CCRT_Longitudinal_Remodeling.csv",
            mut_af5,
        )

        def mut_ledger_cnt(tp, raw):
            txt = re.sub(r"(\|\s*`?AGREE`?\s*\|\s*)(\d+)(\s*\|)",
                         lambda m: f"{m.group(1)}{int(m.group(2)) + 1}{m.group(3)}",
                         raw.decode("utf-8"), count=1)
            open(tp, "w", encoding="utf-8").write(txt)
        test_mutation(
            "NC07_Adjudication_Summary_Count_Mismatch",
            "NC7_LEDGER_COUNT_MISMATCH",
            "audit_reports/01_Round10_Point_by_Point_Audit_and_Closure_R10.md",
            mut_ledger_cnt,
        )

        def mut_docx_bt(tp, _):
            zin = zipfile.ZipFile(tp, "r")
            items = [(zi.filename, zin.read(zi.filename)) for zi in zin.infolist()]
            zin.close()
            with zipfile.ZipFile(tp, "w", zipfile.ZIP_DEFLATED) as zout:
                for fn, data in items:
                    if fn == "word/document.xml":
                        s = re.sub(r"(<w:t[^>]*>)([^<]+)(</w:t>)", r"\1`\2`\3", data.decode("utf-8"), count=1)
                        data = s.encode("utf-8")
                    zout.writestr(fn, data)
        test_mutation(
            "NC08_DOCX_Leaked_Backtick",
            "NC8_DOCX_BACKTICK_LEAK",
            "submission_Human_Genomics/Cover_Letter_Human_Genomics.docx",
            mut_docx_bt,
        )

        def mut_umap_qa(tp, raw):
            qd = json.loads(raw.decode("utf-8"))
            qd["fig2a_total_plotted_cells"] = 75427
            qd["fig2a_lineage_counts"].pop("NK", None)
            open(tp, "w", encoding="utf-8").write(json.dumps(qd, indent=2))
        test_mutation(
            "NC09_Fig2A_Missing_UMAP_Lineage_75427",
            "NC9_UMAP_LINEAGE_MISSING",
            "figures/qa/Fig2_qa.json",
            mut_umap_qa,
        )

        test_mutation(
            "NC10_AF6_Mislabeled_Lipo8_Glyco5_Row",
            "NC10_AF6_LIPO_GLYCO_MISLABEL",
            "submission_Human_Genomics/Additional_files/Additional_file_6_Clinical_Models_Reliability_and_Nulls.csv",
            lambda tp, raw: open(tp, "w", encoding="utf-8").write(raw.decode("utf-8").replace("SamePatient_4Model_RoR_Lipo8_vs_Glyco5", "SamePatient_4Model_RoR_D_vs_A", 1)),
        )

        test_mutation(
            "NC11_Wrong_Shifted_IPCW_RMST_ESS_82_4",
            "NC11_WRONG_IPCW_ESS",
            "submission_Human_Genomics/Additional_files/Additional_file_6_Clinical_Models_Reliability_and_Nulls.csv",
            lambda tp, raw: open(tp, "w", encoding="utf-8").write(raw.decode("utf-8").replace("83.0/75.5", "82.4/74.7")),
        )

        def mut_abs_words(tp, _):
            zin = zipfile.ZipFile(tp, "r")
            items = [(zi.filename, zin.read(zi.filename)) for zi in zin.infolist()]
            zin.close()
            extra = " " + " ".join(["word"] * 180)
            with zipfile.ZipFile(tp, "w", zipfile.ZIP_DEFLATED) as zout:
                for fn, data in items:
                    if fn == "word/document.xml":
                        s = data.decode("utf-8").replace("Whole-tumor RNA profiles", "Whole-tumor RNA profiles" + extra, 1)
                        data = s.encode("utf-8")
                    zout.writestr(fn, data)
        test_mutation(
            "NC12_English_DOCX_Abstract_Over_350_Words",
            "NC12_ABSTRACT_WORD_LIMIT",
            "submission_Human_Genomics/Manuscript_Human_Genomics.docx",
            mut_abs_words,
        )

        # --- NEW Round-10 Mandatory Negative Controls NC13..NC22 ---
        # NC13 (①): Replace 1 K gene symbol (FCN1 -> MSR1), keeping exact 13-gene count and 4/8 overlap
        test_mutation(
            "NC13_K_Symbol_Substitution_SameCount13",
            "NC13_K_SYMBOL_MISMATCH",
            "submission_Human_Genomics/Manuscript_Human_Genomics.md",
            lambda tp, raw: open(tp, "w", encoding="utf-8").write(raw.decode("utf-8").replace("FCGR3A, FCN1, ITGAM", "FCGR3A, MSR1, ITGAM", 1)),
        )

        # NC14 (②): Replace KRT6A with KRT14 in Epi_Marker
        test_mutation(
            "NC14_Epi_Marker_KRT6A_to_KRT14",
            "NC14_EPI_MARKER_KRT14",
            "submission_Human_Genomics/Manuscript_Human_Genomics.md",
            lambda tp, raw: open(tp, "w", encoding="utf-8").write(raw.decode("utf-8").replace("KRT5, KRT6A, KRT8", "KRT5, KRT14, KRT8", 1)),
        )

        # NC15 (③): Classifier vs K intersection shifts from 4/8 to 7/8
        test_mutation(
            "NC15_Classifier_K_Overlap_4of8_to_7of8",
            "NC15_CLASSIFIER_K_OVERLAP",
            "scripts/02_scrna_umaps_spatial_and_cna_R10.R",
            lambda tp, raw: open(tp, "w", encoding="utf-8").write(
                raw.decode("utf-8").replace('"CD14","CSF1R","FCER1G","TYROBP"', '"APOE","CSF1R","SPP1","TREM2"', 1)
            ),
        )

        # NC16 (④): Conflate 2,493-set q37 comparison with 127-set zero-crossing interval
        test_mutation(
            "NC16_Conflate_2493_q37_with_127_ZeroCrossing",
            "NC16_M2_2493_127_CONFLATION",
            "submission_Human_Genomics/Manuscript_Human_Genomics.md",
            lambda tp, raw: open(tp, "w", encoding="utf-8").write(
                raw.decode("utf-8").replace(
                    "Against `2,493` matched gene sets, only `quanTIseq` and `CIBERSORT-ABS` met the `q37` threshold of `0.05` (both `0.0247`, compared with `0.184` for `CIBERSORT` and `0.718` for `xCell`).",
                    "Against `2,493` matched gene sets, `M` met `q37 = 0.0247` on `quanTIseq` and `CIBERSORT-ABS` while crossing zero on `CIBERSORT` and `xCell`.",
                    1,
                )
            ),
        )

        # NC17 (⑤): Mix 64 analyzed samples and atlas-only donor 321 into 44-45 donor denominator
        test_mutation(
            "NC17_Pool_64_Analyzed_and_Donor321_into_44_45",
            "NC17_DONOR_321_DENOMINATOR_MIX",
            "submission_Human_Genomics/Manuscript_Human_Genomics.md",
            lambda tp, raw: open(tp, "w", encoding="utf-8").write(
                raw.decode("utf-8").replace(
                    "`64` analyzed samples from `44–45` donors, plus one atlas-only sample from an additional donor without a baseline visit",
                    "`64` analyzed samples plus `1` baseline-absent atlas-only sample across `44–45` donors",
                    1,
                )
            ),
        )

        # NC18 (⑥): Put study-wide 64+1 sample count into GSE297041 single-cohort Table 1 row
        test_mutation(
            "NC18_StudyWide_64Plus1_in_GSE297041_Table1_Row",
            "NC18_GSE297041_SINGLE_COHORT_64PLUS1",
            "submission_Human_Genomics/Manuscript_Human_Genomics.md",
            lambda tp, raw: open(tp, "w", encoding="utf-8").write(
                raw.decode("utf-8").replace(
                    "`17` analyzed visits and `1` atlas-only visit from donor `321`",
                    "`64` analyzed + `1` atlas-only sample `321`",
                    1,
                )
            ),
        )

        # NC19 (⑦): Drop 12 shared GSE208653 OM10 exact q24 values in AF3 (36/48 archived vs 48 promised)
        def mut_af3_q24(tp, raw):
            rows = list(csv.reader(raw.decode("utf-8-sig").splitlines()))
            hdr = rows[0]
            ci, ni = hdr.index("cohort_or_scope"), hdr.index("method_and_multiplicity_notes")
            for r in rows[1:]:
                if r[ci] == "GSE208653" and "exact_perm_BH_q24_OM10=" in r[ni]:
                    r[ni] = re.sub(r"exact_perm_BH_q24_OM10=[0-9.]+", "exact_perm_BH_q24_OM10=NA", r[ni])
            with open(tp, "w", encoding="utf-8", newline="") as fh:
                csv.writer(fh).writerows(rows)
        test_mutation(
            "NC19_AF3_Incomplete_Exact_q24_Archive_36of48",
            "NC19_AF3_EXACT_Q24_ARCHIVE_SCOPE",
            "submission_Human_Genomics/Additional_files/Additional_file_3_scRNA_and_GeoMx_Segregation.csv",
            mut_af3_q24,
        )

        # NC20 (⑧): Misround 857890 leverage h to 0.505 while keeping direct HC3 P = 0.505 untouched
        test_mutation(
            "NC20_Misround_857890_Hat_to_0505_Keep_HC3_P_0505",
            "NC20_HAT_857890_ROUNDING_0505",
            "submission_Human_Genomics/Manuscript_Human_Genomics.md",
            lambda tp, raw: open(tp, "w", encoding="utf-8").write(
                raw.decode("utf-8").replace("`857890` (`h = 0.504`)", "`857890` (`h = 0.505`)", 1)
            ),
        )

        # NC21 (⑨): Mutate 8-df homoscedastic interval in Audit 02 away from actual result table
        test_mutation(
            "NC21_Audit_8df_Homoscedastic_CI_Mismatch",
            "NC21_AUDIT_8DF_CI_MISMATCH",
            "audit_reports/02_B01_B04_Mandatory_Closure_and_Patch_Verification_R10.md",
            lambda tp, raw: open(tp, "w", encoding="utf-8").write(
                raw.decode("utf-8").replace("[-0.616674, -0.538759]", "[-0.715200, -0.440200]", 1)
            ),
        )

        # NC22 (⑩): Alter 1 byte of frozen R9/R10 composite figure Fig1.pdf
        f1_prod_tmp = os.path.join(tmpdir, "figures/Fig1.pdf")
        f1_prod_bak = open(f1_prod_tmp, "rb").read()
        try:
            def mut_frozen_r9_fig(tp, raw):
                tampered = raw[:-1] + (b"Z" if raw[-1:] != b"Z" else b"W")
                open(f1_prod_tmp, "wb").write(tampered)
                open(tp, "wb").write(tampered)
            test_mutation(
                "NC22_Byte_Alter_Frozen_R9_Composite_Figure",
                "NC22_R9_FROZEN_FIGURE_TAMPER",
                "submission_Human_Genomics/Figures/Fig1.pdf",
                mut_frozen_r9_fig,
            )
        finally:
            open(f1_prod_tmp, "wb").write(f1_prod_bak)

        all_ok = all(r["detected"] for r in results)
        for r in results:
            status = "PASS (caught)" if r["detected"] else "FAIL (missed!)"
            print(f"[NEG-CTRL] {r['control_id']:50s} -> {status} | {r['sample_message'][:105]}")
        if report_json_path:
            with open(report_json_path, "w", encoding="utf-8") as fh:
                json.dump({"n_controls": len(results), "n_caught": sum(r["detected"] for r in results), "results": results}, fh, indent=2)
        return 0 if all_ok else 1
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def main() -> int:
    ap = argparse.ArgumentParser(description="Human Genomics R10 Integrity Verifier")
    ap.add_argument("--mode", choices=["code-archive", "post-production", "full-delivery"], default="post-production")
    ap.add_argument("--root", default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument("--self-test-negative-controls", action="store_true")
    ap.add_argument("--negative-control-report", default=None)
    args = ap.parse_args()

    if args.self_test_negative_controls:
        return run_negative_control_selftests(args.root, args.negative_control_report)

    v = Verifier(args.root)
    if args.mode == "code-archive":
        v.verify_code_archive()
    elif args.mode == "post-production":
        v.verify_post_production()
    elif args.mode == "full-delivery":
        v.verify_full_delivery()

    print(f"[VERIFY R10 | mode={args.mode}] PASS={v.passes} | WARN={len(v.warns)} | FAIL={len(v.fails)}")
    for w in v.warns:
        print("  WARN:", w)
    for f in v.fails:
        print("  FAIL:", f, file=sys.stderr)
    return 0 if not v.fails else 1


if __name__ == "__main__":
    sys.exit(main())
