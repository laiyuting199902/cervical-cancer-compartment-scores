#!/usr/bin/env python3
"""Render the study figures from the exported analysis tables.

Read the two pre-rendered reference assets from ref_data/frozen_p2_assets.
Use --verify-shuffle-invariance to test reproducibility under row reordering.
"""
from pathlib import Path
import argparse
import collections
import csv
import gzip
import hashlib
import json
import math
import os
import random
import shutil
import sys
import tempfile

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse, Rectangle
from PIL import Image

FROZEN_FIG4_SHA256 = "6e0291cb5074163245375d6e2ba795bdc16bf47aab55e794e733b3dcbeb627f8"
FROZEN_GA_SHA256 = "820b24f8de2f236200ed4ac8be96069fe4dd381dc93ffe48fed22829dee5a2c2"

WIDTH_MM = 170.0
W = WIDTH_MM / 25.4 * 72.0

I = "#162F48"
g = "#465F73"
sl = "#7C94A5"
grid = "#DAE5E9"
pale = "#F1F6F7"
A = "#007C75"
M = "#C3452D"
K = "#76539F"
D = "#305C9D"
E = "#11637F"
Y = "#B46B09"

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial"],
    "text.color": I,
    "axes.labelcolor": I,
    "xtick.color": g,
    "ytick.color": g,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": sl,
    "axes.linewidth": 0.5,
    "axes.labelsize": 7.0,
    "axes.labelpad": 3.0,
    "xtick.major.size": 2.0,
    "ytick.major.size": 2.0,
    "xtick.major.width": 0.5,
    "ytick.major.width": 0.5,
    "xtick.major.pad": 2.3,
    "ytick.major.pad": 2.3,
    "xtick.labelsize": 6.6,
    "ytick.labelsize": 6.6,
    "font.size": 7.0,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "svg.hashsalt": "r9hg",
    "lines.solid_capstyle": "round",
})


def cmap(c):
    return colors.LinearSegmentedColormap.from_list("local", c)


div = cmap(["#215391", "#659AD2", "#C8E1ED", "#F7F8F5", "#F6D2A8", "#DA7453", "#A13034"])

PAL_12 = [
    ("epithelial_tumor_candidate", "Epithelial", A),
    ("myeloid", "Myeloid", M),
    ("neutrophil", "Neutrophil", "#E28B2F"),
    ("T_NK_cytotoxic", "Cyto T/NK", D),
    ("T_cell", "T cell", "#6DAFDB"),
    ("NK", "NK", K),
    ("CAF_candidate", "CAF", "#439E78"),
    ("endothelial", "Endothelial", "#43B4AE"),
    ("plasma", "Plasma", "#C04084"),
    ("B_pDC_candidate", "B / pDC", "#F092B0"),
    ("erythroid", "Erythroid", "#8FA1B2"),
    ("mast", "Mast", "#AD8826"),
]
A_COL = "mTORC1_MetabCore"
M_COL = "Mtx_Mac"

TABLE_MAP = {
    "ora": "01_gse235046_multibackground_enrichment.tsv",
    "bmdm": "01_gse235046_sample_scores.tsv",
    "disc": "01_discovery_compartment_gene_table.tsv",
    "umap": "02_gse297041_umap_cells_81420.tsv.gz",
    "ext": "02_external14_3tier_donor_scores.tsv",
    "ext_sum": "02_external14_3tier_summary.tsv",
    "geomx": "02_gse316098_geomx_roi_scores.tsv",
    "geomxmean": "02_gse316098_normal_vs_tumor_patient_means.tsv",
    "gt": "02_gse316098_normal_vs_tumor_tests.tsv",
    "vis": "02_gse208654_visium_spot_scores.tsv.gz",
    "vismean": "02_gse208654_visium_summary.tsv",
    "stg": "02_scrna_progression_trends.tsv",
    "late": "03_latest12_all_donors_evaluability.tsv",
    "late_sum": "03_latest7_donor_component_summary.tsv",
    "bulk": "03_gse297038_paired_sample_scores.tsv",
    "loo": "03_gse297038_all12_loo_and_convex_hull.tsv",
    "reg": "03_gse297038_change_score_regressions.tsv",
    "dist": "03_gse297038_comparator_intercept_distributions.tsv",
    "syn": "03_synthetic_bulk_decomposition.tsv",
    "sub": "03_same_myeloid_subtype_longitudinal.tsv",
    "m2": "04_tcga_m2_purity_and_100k_strict.tsv",
    "nulls2493": "04_tcga_m2_strict2493_purity289_nulls.tsv",
    "boot": "04_tcga_m2_purity_boot3000_bonf4.tsv",
    "pan": "04_tcga_afree_myeloid_specificity_benchmark.tsv",
    "pur": "04_tcga_purity_and_3q26_correlations.tsv",
    "rel": "04_bulk_split_half_reliability.tsv",
    "null": "04_random_gene_permutation_nulls.tsv",
    "comp": "04_tcga_subarm_glyco5_vs_lipo8_bootstrap.tsv",
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for ch in iter(lambda: fh.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def load_all_tables(res_dir: Path, shuffle_seed: int = None) -> dict:
    rng = random.Random(shuffle_seed) if shuffle_seed is not None else None
    out = {}
    for k, fn in TABLE_MAP.items():
        fp = res_dir / fn
        assert fp.is_file(), f"Missing required result table for figures: {fp}"
        opener = gzip.open if fn.endswith(".gz") else open
        with opener(fp, "rt", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        if rng is not None:
            rng.shuffle(rows)
        out[k] = rows
    return out


def get_row(rows, **q):
    t = [r for r in rows if all(r[k] == str(v) for k, v in q.items())]
    assert len(t) == 1, f"Expected unique key match for {q}, got {len(t)}"
    return t[0]


def vals(tb, k):
    return np.array([float(x[k]) for x in tb], dtype=float)


def ids(tb, k):
    return np.array([x[k] for x in tb])


def smooth(y, x, bw=None):
    y = np.asarray(y, dtype=float)
    s = bw or max(0.001, float(np.std(y)) * 0.36)
    return np.exp(-0.5 * ((np.asarray(x, dtype=float)[:, None] - y) / s) ** 2).sum(1)


def convex_hull_2d(points):
    s = sorted(map(tuple, points))
    def half(ps):
        a = []
        for p in ps:
            while len(a) > 1 and (a[-1][0] - a[-2][0]) * (p[1] - a[-2][1]) <= (a[-1][1] - a[-2][1]) * (p[0] - a[-2][0]):
                a.pop()
            a.append(p)
        return a[:-1]
    return np.array(half(s) + half(s[::-1]))


def fmt_sci_p(p_val: float) -> str:
    if p_val <= 0:
        return "0"
    exp10 = int(math.floor(math.log10(p_val)))
    mant = p_val / (10.0 ** exp10)
    sup_map = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return f"{mant:.2f} × 10{str(exp10).translate(sup_map)}"


class FigureSuiteBuilder:
    def __init__(self, tables: dict, fig_dir: Path, qa_dir: Path):
        self.tables = tables
        self.fig_dir = fig_dir
        self.qa_dir = qa_dir
        self.fig_dir.mkdir(parents=True, exist_ok=True)
        self.qa_dir.mkdir(parents=True, exist_ok=True)
        self.prov_rows = []
        self.f = None
        self.H = 0.0
        self.key = ""
        self.extra_qa = {}

    def rec(self, panel: str, table_key: str, filter_key: str, denom: str,
            direction: str, full_val, disp_val: str):
        self.prov_rows.append({
            "figure": self.key,
            "panel": panel,
            "source_table": TABLE_MAP[table_key],
            "filter_key": filter_key,
            "denominator": str(denom),
            "direction": direction,
            "full_precision_value": f"{float(full_val):.12g}" if isinstance(full_val, (int, float, np.floating)) else str(full_val),
            "displayed_value": str(disp_val),
        })

    def page(self, k, h):
        self.H = float(h)
        self.key = "Fig" + str(k)
        self.f = plt.figure(figsize=(W / 72.0, self.H / 72.0))
        self.extra_qa = {}

    def ax(self, x, y, w, h):
        return self.f.add_axes([x / W, 1.0 - (y + h) / self.H, w / W, h / self.H])

    def t(self, x, y, s, sz=7.0, c=I, b=False, ha="left", **kw):
        return self.f.text(x / W, 1.0 - y / self.H, s, va="center", ha=ha, color=c,
                           fontsize=sz, weight="bold" if b else "normal", **kw)

    def title(self, x, y, p, topic):
        self.t(x, y, p, 11.4, A, True)
        self.t(x + 15, y, topic, 9.0, I, True)

    def marker(self, x, y, c, m="o", size=5.0):
        self.f.add_artist(Line2D([x / W], [1.0 - y / self.H], color=c, marker=m,
                                 markersize=size, mec="white", mew=0.4, transform=self.f.transFigure))

    def tile(self, z, a, r, c, lim=1.0, num=True, fs=6.9, top=True, cm=div):
        a = np.asarray(a, dtype=float)
        z.imshow(np.clip(a, -lim, lim), cmap=cm, aspect="auto", vmin=-lim, vmax=lim, interpolation="none")
        z.spines[:].set_visible(False)
        z.set_xticks(range(len(c)), c)
        z.set_yticks(range(len(r)), r)
        z.tick_params(length=0, pad=3)
        if top:
            z.xaxis.tick_top()
        for j in range(len(c) - 1):
            z.axvline(j + 0.5, lw=1.0, color="white")
        for j in range(len(r) - 1):
            z.axhline(j + 0.5, lw=1.0, color="white")
        if num:
            for (i, j), v in np.ndenumerate(a):
                z.text(j, i, f"{v:+.2f}".replace("-", "−"), size=fs, va="center", ha="center",
                       c="white" if abs(v) > 0.7 * lim else I, weight="bold")

    def cb(self, x, y, w, cm, l, r, label=None):
        z = self.ax(x, y, w, 5)
        z.imshow(np.arange(256).reshape(1, -1), cmap=cm, aspect="auto")
        z.set_axis_off()
        self.t(x, y + 11, l, 6.5, g)
        self.t(x + w, y + 11, r, 6.5, g, ha="right")
        if label:
            self.t(x + w * 0.5, y + 11, label, 6.5, g, ha="center")

    @staticmethod
    def atlas(z):
        z.set(xlim=(-18, 18), ylim=(-17.5, 18.5))
        z.set_axis_off()
        z.set_rasterization_zorder(0)

    def finish(self, groups=(), pdf_pages=None):
        self.f.canvas.draw()
        rnd = self.f.canvas.get_renderer()
        err = []
        min_fs = 999.0
        n_texts = 0
        all_texts = [
            *self.f.texts,
            *[
                i
                for z in self.f.axes
                if z.axison
                for i in [*z.texts, *z.get_xticklabels(), *z.get_yticklabels(), z.xaxis.label, z.yaxis.label]
            ],
        ]
        for a in all_texts:
            if not a.get_visible() or not a.get_text():
                continue
            n_texts += 1
            fs = float(a.get_fontsize())
            min_fs = min(min_fs, fs)
            bb = a.get_window_extent(rnd).transformed(self.f.transFigure.inverted())
            if bb.x0 < 0 or bb.y0 < 0 or bb.x1 > 1 or bb.y1 > 1:
                err.append(a.get_text())
            assert fs >= 6.5 - 1e-6, f"{self.key} text '{a.get_text()}' fontsize {fs} < 6.5 pt"

        assert not err, f"{self.key} out-of-bounds text elements: {err}"

        min_lw = 999.0
        for z in self.f.axes:
            for ln in z.lines:
                if ln.get_visible() and ln.get_linewidth() > 0:
                    min_lw = min(min_lw, float(ln.get_linewidth()))
            for sp in z.spines.values():
                if sp.get_visible() and sp.get_linewidth() > 0:
                    min_lw = min(min_lw, float(sp.get_linewidth()))
        if min_lw < 999.0:
            assert min_lw > 0.25, f"{self.key} min stroke width {min_lw} <= 0.25 pt"

        for gr in groups:
            assert np.ptp(np.array([z.get_position().bounds for z in gr])[:, [1, 3]], axis=0).max() < 1e-7

        if pdf_pages is not None:
            pdf_pages.savefig(self.f, dpi=500)

        path = self.fig_dir / self.key
        self.f.savefig(str(path) + ".pdf", dpi=500, metadata={"CreationDate": None})
        self.f.savefig(str(path) + ".svg", dpi=420, metadata={"Date": None})
        self.f.savefig(str(path) + ".png", dpi=600)
        im = Image.open(str(path) + ".png")
        im_qa = im.copy()
        im_qa.thumbnail((960, 1100))
        im_qa.save(self.qa_dir / f"{self.key}.png")
        im_qa.save(self.fig_dir / f"{self.key}_preview.png")

        height_mm = round(self.H / 72.0 * 25.4, 2)
        qa_obj = {
            "figure": self.key,
            "width_mm": WIDTH_MM,
            "height_mm": height_mm,
            "min_fontsize_pt": round(min_fs, 3),
            "min_linewidth_pt": round(min_lw if min_lw < 999.0 else 0.5, 3),
            "n_visible_text_objects": n_texts,
            "out_of_bounds_count": len(err),
            "pdf_fonttype": 42,
            **self.extra_qa,
        }
        (self.qa_dir / f"{self.key}_qa.json").write_text(json.dumps(qa_obj, indent=2), encoding="utf-8")
        plt.close(self.f)
        print(f"[Figures] {self.key} rendered OK | {WIDTH_MM:.1f}x{height_mm:.1f} mm | min_font={min_fs:.2f} pt | oob=0", flush=True)

    # --------------------------------------------------------------------------
    # Figure 1
    # --------------------------------------------------------------------------
    def fig1(self):
        self.page(1, 490)
        ora = self.tables["ora"]
        b_raw = self.tables["bmdm"]
        genes = sorted(self.tables["disc"], key=lambda r: r["gene"])

        self.title(6, 11, "A", "Enrichment across mapping rules")
        self.title(247, 11, "B", "Factorial responses in macrophages")
        self.t(6, 28, "GSE235046    /    Curated pathways", 7.3, g)
        self.t(247, 28, "Three replicates per condition   ·   log₂(CPM + 1)", 7.2, g)

        cat = ["Mito_Lysosome_Perox", "AA_1C_Glutathione_ISR", "Innate_Inflammasome_Ion",
               "mTORC1_NutrientSensing", "CellCycle_Mitosis_DDR", "ECM_CAF_TGFb_Wnt"]
        bg = [
            "LegacyCandidateFG_AllMapped_11974",
            "SingleTable_AllMapped_11974",
            "SingleTable_BaseMeanGe25_10748",
            "SingleTable_ObservedUnion_Unique_All5Padj_10654",
            "Conditional_CandidateABC_1257",
        ]
        cc = ["L", "U", "B", "S", "C"]
        z = self.ax(90, 57, 141, 106)
        z.set_xlim(-0.55, 10.55)
        z.set_ylim(5.6, -0.6)
        z.spines[:].set_visible(False)
        z.set_yticks(range(6), ["Mito / lysosome", "AA / 1C / ISR", "Innate / ion",
                                "Nutrient sensing", "Cell cycle / DDR", "ECM / TGFβ / Wnt"])
        z.tick_params(length=0)
        z.xaxis.tick_top()
        z.set_xticks([0, 1, 2, 3, 4, 6, 7, 8, 9, 10], cc * 2)
        for i in (0, 2, 4):
            z.axhspan(i - 0.48, i + 0.48, color=pale, lw=0)
        cm = cmap(["#F5C78B", "#D96040", "#8A203D"])
        cold = cmap(["#A1D8CE", "#268C95", "#134975"])
        n_zero_dashes = 0
        for j, (s, co, col) in enumerate([("Up", cm, M), ("Down", cold, E)]):
            self.t(122 + j * 76, 39, "Induced" if j == 0 else "Repressed", 7.3, col, True, "center")
            for k, bgk in enumerate(bg):
                for i, ca in enumerate(cat):
                    r = get_row(ora, pathway=ca, background_scheme=bgk)
                    q = float(r["fdr_" + s + "_12joint"])
                    hits = int(r["n_TierAB_" + s])
                    p_in_bg = int(r["panel_in_background"])
                    v = float(hits) / float(p_in_bg)
                    assert 0 < q <= 1
                    xpos = k + 6 * j
                    if hits == 0:
                        # Local R9 fix: plot an actual dash when hits == 0 matching 'Dash  0 hits' legend
                        z.plot([xpos - 0.18, xpos + 0.18], [i, i], c=sl, lw=0.95, zorder=3)
                        n_zero_dashes += 1
                    else:
                        z.scatter(
                            xpos, i, s=95.0 * v,
                            fc=co(float(min(-np.log10(q) / 16.0, 1.0))) if q < 0.05 else "white",
                            ec="none" if q < 0.05 else (Y if q < 0.10 else sl),
                            lw=0.75, zorder=3,
                        )
                    if bgk in ("SingleTable_ObservedUnion_Unique_All5Padj_10654", "Conditional_CandidateABC_1257") and ca == "mTORC1_NutrientSensing" and s == "Up":
                        self.rec("1A", "ora", f"background_scheme={bgk};pathway={ca};dir={s}",
                                 f"N={r['N_background']};panel={p_in_bg}", "Induced_ORA", q, f"hits={hits}/{p_in_bg};q12={q:.4f}")
        assert n_zero_dashes == 15, f"Expected 15 zero-hit cells in Fig. 1A, found {n_zero_dashes}"
        self.extra_qa["fig1a_zero_hit_dashes_drawn"] = n_zero_dashes
        self.t(7, 178, "L   legacy      U   unified      B   base mean ≥25", 6.7, g)
        self.t(7, 190, "S   strict 10,654      C   conditional 1,257", 6.7, g)
        self.t(7, 203, "Hit fraction", 6.6, g)
        for j, frac in enumerate([0.25, 0.5, 1.0]):
            self.marker(58 + j * 41, 203, sl, size=math.sqrt(95.0 * frac))
            self.t(65 + j * 41, 203, str(int(frac * 100)) + "%", 6.5, g)
        self.t(7, 215, "Solid   q₁₂ < .05      Open   q₁₂ ≥ .05      Dash   0 hits", 6.6, g)

        cond = ["Media", "LPS", "CS", "LPS_CS", "LPS_CS_Torin"]
        b = sorted(b_raw, key=lambda r: (cond.index(r["condition"]), int(r["replicate"]), r["sample"]))
        sets = [
            ("Mtx_Mac", "M   Myeloid", M),
            ("Mac_Marker", "K   Macrophage", K),
            ("mTORC1_MetabCore", "A   Metabolic", A),
            ("Mtx_Epi", "Epi31   Stress", E),
        ]
        gs = []
        for i, (k, lab, c) in enumerate(sets):
            x = 247 + (i % 2) * 117
            y = 44 + (i // 2) * 86
            self.t(x, y, lab, 7.1, c, True)
            vals1 = vals(b, k).reshape(5, 3)
            mu = vals1.mean(1)
            inter = float(mu[0] + mu[3] - mu[1] - mu[2])
            disp_inter = f"{inter:+.2f}".replace("-", "−")
            self.t(x + 108, y, disp_inter, 7.0, c, True, "right")
            self.rec("1B", "bmdm", f"module={k};contrast=LPSxCS", "12 (4x3)", "LPSxCS_interaction", inter, disp_inter)
            z = self.ax(x + 20, y + 11, 87, 51)
            gs.append(z)
            z.spines["left"].set_visible(False)
            z.tick_params(length=0)
            z.set_xlim(-0.25, 2.9)
            z.set_xticks([0, 1, 2.45], ["CS−", "CS+", "+Tor"])
            z.axvspan(1.95, 2.9, color=pale, lw=0)
            z.set_axisbelow(True)
            z.grid(axis="y", lw=0.45, c=grid)
            for j in (0, 1):
                z.plot([0, 1], mu[[j, j + 2]], ls="-" if j else "--", c=c, lw=1.3 if j else 0.9)
            for j in range(5):
                xj = [0, 0, 1, 1, 2.45][j]
                z.scatter(xj + np.array([-0.10, 0.0, 0.10]), vals1[j], s=12,
                          fc=c if j in [1, 3, 4] else "white", ec=c, lw=0.6, zorder=4)
            z.set_ylim(vals1.min() - 0.12, vals1.max() + 0.12)
            z.locator_params(axis="y", nbins=3)
        self.t(247, 207, "Solid   +LPS      Dashed   −LPS      +Tor   dual + Torin-1", 6.5, g)
        self.t(247, 217, "Values at top right are LPS × CS interactions.", 6.5, g)

        self.title(6, 237, "C", "Sentinel transcript profiles")
        self.title(246, 237, "D", "Human compartment screen")
        self.t(6, 252, "Mouse expression    /    15 samples", 7.2, g)
        n_orth = len(genes)
        assert n_orth == 538
        self.t(246, 252, f"{n_orth} induced orthologs    /    untreated donors", 7.2, g)

        names = ["Nlrp3", "Aqp9", "Mthfd2", "Herpud1", "Chac1", "Asns", "Psat1", "Mcu", "Cdk1", "Tgfb3"]
        Z = np.array([vals(b, "gene_" + n) for n in names])
        Z = (Z - Z.mean(1)[:, None]) / Z.std(1, ddof=1)[:, None]
        z = self.ax(62, 282, 164, 152)
        z.imshow(Z, cmap=div, vmin=-2, vmax=2, aspect="auto", interpolation="none")
        z.axis("off")
        for j, l in enumerate(["Media", "LPS", "CS", "Dual", "+Tor"]):
            self.t(62 + (j + 0.5) * 164 / 5, 271, l, 7.0, g, True, "center")
            if j:
                z.axvline(3 * j - 0.5, lw=2.5, c="white")
        for j, l in enumerate(names):
            y = 282 + (j + 0.5) * 15.2
            self.t(49, y, l, 7.15, I, False, "right", style="italic")
            z.add_patch(Rectangle((-1.23, j - 0.44), 0.48, 0.88,
                                  fc=([M] * 4 + [sl] + [E] * 3 + [D] * 2)[j], ec="none", clip_on=False))
            if j:
                z.axhline(j - 0.5, lw=1.9 if j in (4, 5, 8) else 0.62, c="white")
        self.cb(82, 445, 122, div, "−2", "+2", "Row z")
        for j, (l, c) in enumerate([("M", M), ("ISR", sl), ("Epi31", E), ("Down", D)]):
            self.marker(20 + j * 52, 476, c, "s")
            self.t(26 + j * 52, 476, l, 7.0, g)

        u = vals(genes, "delta_Myel_minus_Epi_GSE197461")
        v = vals(genes, "delta_Myel_minus_Epi_GSE297041d")
        z = self.ax(277, 290, 174, 144)
        xlim = (-9.0, 9.25)
        ylim = (-6.3, 9.6)
        z.set_xlim(*xlim)
        z.set_ylim(*ylim)
        z.set_xticks([-8, -4, 0, 4, 8])
        z.set_yticks([-6, -3, 0, 3, 6, 9])
        z.set_xlabel("GSE197461    ·    myeloid − epithelial")
        z.set_ylabel("GSE297041    ·    myeloid − epithelial")
        for h in (-1, 1):
            z.axvline(h, ls=":", c=sl, lw=0.6)
            z.axhline(h, ls=":", c=sl, lw=0.6)
        labels = ids(genes, "compartment_class")
        coords = {
            "CCL3": (6.1, 8.6), "NLRP3": (3.6, 7.7), "OSM": (7.4, 2.4),
            "CXCL2": (-3.7, 4.5), "CD24": (-5.9, -5.55), "PSAT1": (-5.6, -0.33), "ASNS": (2.9, -3.5),
        }
        zx = self.ax(277, 264, 174, 24)
        zy = self.ax(453, 290, 22, 144)
        class_counts = {}
        min_edge_clearance_pt = 999.0
        tor_fc = vals(genes, "log2FC_torin_vs_dual")
        for k, c, scale, alpha in [("Shared_or_Unassigned", "#9CB3BF", 0.32, 0.38), ("Mtx_Epi", E, 1.0, 0.95), ("Mtx_Mac", M, 1.0, 0.95)]:
            m = labels == k
            cnt_k = int(m.sum())
            class_counts[k] = cnt_k
            pts_area = scale * (8.0 + np.clip(-tor_fc[m], 0.0, 5.0) * 4.0)
            rad_pt = np.sqrt(pts_area / math.pi) + (0.2 if scale == 1.0 else 0.0)
            dx_pt = np.minimum(u[m] - xlim[0], xlim[1] - u[m]) / (xlim[1] - xlim[0]) * 174.0 - rad_pt
            dy_pt = np.minimum(v[m] - ylim[0], ylim[1] - v[m]) / (ylim[1] - ylim[0]) * 144.0 - rad_pt
            min_edge_clearance_pt = min(min_edge_clearance_pt, float(dx_pt.min()), float(dy_pt.min()))
            z.scatter(u[m], v[m], s=pts_area, color=c, edgecolor="white" if scale == 1.0 else "none", lw=0.4, alpha=alpha)
            for a, lo, val, vertical in [(zx, xlim, u[m], 0), (zy, ylim, v[m], 1)]:
                x = np.linspace(*lo, 200)
                a.axis("off")
                y = smooth(val, x, 0.62) / len(val)
                if vertical:
                    a.set_ylim(*lo)
                    a.fill_betweenx(x, 0, y, fc=c, alpha=0.21)
                    a.plot(y, x, c=c, lw=0.75)
                else:
                    a.set_xlim(*lo)
                    a.fill_between(x, 0, y, fc=c, alpha=0.21)
                    a.plot(x, y, c=c, lw=0.75)
        assert class_counts == {"Shared_or_Unassigned": 461, "Mtx_Epi": 31, "Mtx_Mac": 46}
        assert min_edge_clearance_pt > 2.0, f"Fig. 1D marker edge clearance {min_edge_clearance_pt:.2f} pt <= 2.0 pt"
        self.extra_qa["fig1d_total_orthologs"] = n_orth
        self.extra_qa["fig1d_min_marker_clearance_pt"] = round(min_edge_clearance_pt, 3)

        gene_names = list(ids(genes, "gene"))
        for name, coord in coords.items():
            j = gene_names.index(name)
            c = M if labels[j] == "Mtx_Mac" else E
            z.annotate(name, (u[j], v[j]), coord, ha="center", va="center", c=c,
                       fontsize=6.6, fontweight="bold",
                       arrowprops=dict(arrowstyle="-", color=c, lw=0.6, shrinkA=1, shrinkB=2))
        for x, l_key, disp_prefix, c in [
            (252, "Mtx_Mac", "M", M),
            (311, "Mtx_Epi", "Epi31", E),
            (381, "Shared_or_Unassigned", "Unassigned", sl),
        ]:
            cnt_v = class_counts[l_key]
            self.marker(x, 476, c)
            self.t(x + 6, 476, f"{disp_prefix}   {cnt_v}", 6.9, c, True)
            self.rec("1D", "disc", f"compartment_class={l_key}", str(n_orth), "Myeloid_minus_Epithelial", cnt_v, f"{disp_prefix} {cnt_v}")
        self.finish([gs[:2], gs[2:]])

    # --------------------------------------------------------------------------
    # Figure 2
    # --------------------------------------------------------------------------
    def fig2(self):
        self.page(2, 514)
        u = sorted(
            self.tables["umap"],
            key=lambda r: (r["patient_id"], r["timepoint"], float(r["UMAP_1"]), float(r["UMAP_2"]), r["broad_lineage"]),
        )
        x = vals(u, "UMAP_1")
        y = vals(u, "UMAP_2")
        l = ids(u, "broad_lineage")
        n_cells = len(l)
        n_visits = len({(r["patient_id"], r["timepoint"]) for r in u})
        assert n_cells == 81420 and n_visits == 18
        assert set(l) == {a[0] for a in PAL_12}, f"UMAP lineage mismatch: {set(l) ^ {a[0] for a in PAL_12}}"

        self.title(6, 11, "A", "Single-cell atlas")
        self.t(154, 11, f"GSE297041     /     {n_cells:,} cells     ·     {n_visits} visits     ·     351 cluster pseudobulks", 7.35, g)

        top = []
        lineage_counts = {}
        for j, (label, key0, c) in enumerate([("Lineages", None, I), ("A   Metabolic", A_COL, A), ("M   Myeloid", M_COL, M)]):
            xp = 8 + 160 * j
            self.t(xp + 71, 28, label, 7.9, c, True, "center")
            z = self.ax(xp + 3, 31, 137, 137)
            top.append(z)
            self.atlas(z)
            if j == 0:
                color = {a[0]: a[2] for a in PAL_12}
                z.scatter(x, y, c=[color[k] for k in l], s=0.53, lw=0, zorder=-3)
                for k_idx, (cat, name, col) in enumerate(PAL_12):
                    h = 11 + (k_idx // 3) * 80
                    v = 174 + 10 * (k_idx % 3)
                    cnt = int((l == cat).sum())
                    lineage_counts[cat] = cnt
                    self.marker(h, v, col)
                    self.t(h + 5, v, f"{name}  {cnt:,}", 6.55, I)
                    self.rec("2A", "umap", f"broad_lineage={cat}", str(n_cells), "Cell_Count", cnt, f"{name} {cnt:,}")
                assert sum(lineage_counts.values()) == 81420
            else:
                a = vals(u, key0)
                order = np.argsort(a, kind="mergesort")
                lo, hi = np.percentile(a, [5, 98])
                cm = cmap(["#E2E8EE", "#9ACECA", A, "#00413F"] if j == 1 else ["#E2E8EE", "#F3B69D", M, "#67172B"])
                z.scatter(x[order], y[order], c=a[order], s=0.48, cmap=cm, vmin=lo, vmax=hi, lw=0, zorder=-2)
                self.cb(337 + (j - 1) * 76, 171, 60, cm, f"{lo:.1f}", f"{hi:.1f}", "A" if key0 == A_COL else "M")
        self.extra_qa["fig2a_total_plotted_cells"] = sum(lineage_counts.values())
        self.extra_qa["fig2a_lineage_counts"] = lineage_counts
        self.t(405, 194, "log₂(CPM + 1)   ·   P5–P98", 6.6, g, False, "center")

        self.title(6, 216, "B", "Invasive cancers")
        self.title(250, 216, "C", "GeoMx paired regions")
        ext_sum_rows = [r for r in self.tables["ext_sum"] if r["tier"] == "Tier3_Unified_Marker_QC_16800CommonGenes"]
        n_shared_genes = int(ext_sum_rows[0]["n_common_genes"])
        ext = sorted(
            [r for r in self.tables["ext"] if r["tier"] == "Tier3_Unified_Marker_QC_16800CommonGenes"],
            key=lambda r: r["donor_code"],
        )
        n_ext = len(ext)
        assert n_ext == 14 and n_shared_genes == 16800

        gm = sorted(self.tables["geomx"], key=lambda r: (r["patient_id"], r["roi_id"], r["compartment"]))
        n_gm_pts = len({r["patient_id"] for r in gm})
        n_inv_pairs = sum(1 for r in gm if r["compartment"] == "epi" and r["silva_pattern"] != "normal")
        n_nrm_pairs = sum(1 for r in gm if r["compartment"] == "epi" and r["silva_pattern"] == "normal")
        assert (n_gm_pts, n_inv_pairs, n_nrm_pairs) == (6, 68, 25)

        self.t(6, 232, f"{n_ext} donors    /    unified annotation   ·   {n_shared_genes:,} genes", 7.0, g)
        self.t(250, 232, f"{n_gm_pts} patients    /    {n_inv_pairs} invasive and {n_nrm_pairs} normal pairs", 7.0, g)

        z = self.ax(35, 261, 189, 98)
        z.axhspan(0, 4, facecolor="#FDF4EF")
        z.axhspan(-4, 0, facecolor="#ECF6F5")
        z.set_ylim(-3.9, 3.9)
        z.axhline(0, c=sl, lw=0.65, ls="--")
        z.set_ylabel("Epithelial − myeloid")
        z.set_yticks([-3, 0, 3])
        z.set_xlim(-0.46, 2.58)
        z.set_xticks([0, 1, 2], ["A", "M", "Epi31"])
        all_conc_mask = np.ones(n_ext, dtype=bool)
        for j, (k, mod_key, c, exp_sgn) in enumerate([
            ("A", "mTORC1_MetabCore", A, 1),
            ("M", "Mtx_Mac", M, -1),
            ("E", "Mtx_Epi", E, 1),
        ]):
            v = -vals(ext, k + "_mye_minus_epi")
            srow = get_row(self.tables["ext_sum"], tier="Tier3_Unified_Marker_QC_16800CommonGenes", module=mod_key)
            assert np.isclose(v.mean(), -float(srow["mean_myeloid_minus_epithelial"]), atol=1e-10)
            all_conc_mask &= (np.sign(v) == exp_sgn)
            a = np.linspace(v.min() - 0.40, v.max() + 0.40, 100)
            h = smooth(v, a, 0.166)
            z.fill_betweenx(a, j + 0.07, j + 0.07 + 0.343 * h / h.max(), fc=c, alpha=0.28)
            z.plot(j + 0.07 + 0.343 * h / h.max(), a, c=c, lw=0.8)
            for b_idx, (pref, m, off) in enumerate([("E", "o", -0.32), ("G", "s", -0.20), ("O", "^", -0.08)]):
                vv = v[[r["donor_code"].startswith(pref) for r in ext]]
                jit = np.linspace(-0.044, 0.044, len(vv))
                z.scatter(jit + j + off, vv, marker=m, s=18, fc=c, ec="white", lw=0.42, alpha=0.87, zorder=3)
            z.plot([j - 0.034, j + 0.105], [v.mean()] * 2, c=I, lw=1.45, zorder=9)
            disp_m = f"{v.mean():+.3f}".replace("-", "−")
            self.t(35 + (j + 0.46) / 3.04 * 189, 250, disp_m, 7.5, c, True, "center")
            self.rec("2B", "ext_sum", f"tier=Tier3;module={mod_key}", str(n_ext), "Epithelial_minus_Myeloid", v.mean(), disp_m)

        for j, (coh_name, disp_coh, m) in enumerate([
            ("E-MTAB-11948", "E-MTAB", "o"),
            ("GSE208653", "GSE208653", "s"),
            ("OMIX001005", "OMIX", "^"),
        ]):
            n_c = sum(1 for r in ext if r["cohort"] == coh_name)
            xp = [10, 82, 167][j]
            self.marker(xp, 381, g, m)
            self.t(xp + 6, 381, f"{disp_coh}  ({n_c})", 6.6, g)
        n_conc = int(all_conc_mask.sum())
        p_ext = float(get_row(self.tables["ext_sum"], tier="Tier3_Unified_Marker_QC_16800CommonGenes", module="Mtx_Mac")["exact_signflip_p"])
        self.t(6, 394, f"All three signs concordant in {n_conc}/{n_ext}   ·   P = {fmt_sci_p(p_ext)}", 6.8, I, True)

        z = self.ax(280, 261, 182, 98)
        z.set_xlim(4.8, 8.02)
        z.set_ylim(4.81, 6.35)
        z.set_ylabel("M    ·    log₂ Q3")
        z.set_xticks([5, 6, 7, 8])
        z.set_yticks([5, 5.5, 6])
        z.set_xlabel("A    ·    log₂ Q3", labelpad=1.3)
        gms = self.tables["geomxmean"]
        for j, (comp, cc, m, n) in enumerate([("stroma", M, "^", "Stroma"), ("epi", A, "o", "Epithelium")]):
            xp = 257 + j * 65
            self.marker(xp, 249, cc, m)
            self.t(xp + 6, 249, n, 6.75, g)
            for norm in (True, False):
                sub = [r for r in gm if r["compartment"] == comp and (r["silva_pattern"] == "normal") == norm]
                assert len(sub) == (n_nrm_pairs if norm else n_inv_pairs)
                gx = vals(sub, A_COL)
                gy = vals(sub, M_COL)
                z.scatter(gx, gy, marker=m, s=9 if norm else 12,
                          fc="none" if norm else cc, ec=cc if norm else "white",
                          lw=0.53 if norm else 0.32, alpha=0.55)
                if not norm:
                    ev, vec = np.linalg.eigh(np.cov([gx, gy]))
                    ang = np.degrees(np.arctan2(*vec[:, 1][::-1]))
                    e = Ellipse([gx.mean(), gy.mean()], *(np.sqrt(ev[::-1]) * 3.0), angle=ang,
                                fc=colors.to_rgba(cc, 0.064), ec=cc, lw=0.65, ls="--")
                    z.add_patch(e)
                    assert np.all(e.get_verts() >= z.bbox.min - 0.1) and np.all(e.get_verts() <= z.bbox.max + 0.1)
        self.t(397, 249, "Open   normal", 6.75, g)
        for pid in sorted(set(ids(gm, "patient_id"))):
            pair = []
            for comp in ("stroma", "epi"):
                sub = [r for r in gm if r["patient_id"] == pid and r["silva_pattern"] != "normal" and r["compartment"] == comp]
                pair.append([vals(sub, A_COL).mean(), vals(sub, M_COL).mean()])
            exp = get_row(gms, patient_id=pid, region_scope="Invasive_SilvaABC_68_Pairs")
            assert np.allclose(np.subtract(*pair[::-1]), [float(exp[A_COL]), float(exp[M_COL])])
            z.annotate("", xy=pair[1], xytext=pair[0],
                       arrowprops=dict(arrowstyle="-|>", lw=0.95, color=I, shrinkA=0, shrinkB=0, mutation_scale=7))
        gi = [get_row(self.tables["gt"], region_scope="Invasive_SilvaABC_68_Pairs", module=k) for k in (A_COL, M_COL)]
        assert all(float(r["fdr_19modules"]) == float(gi[0]["fdr_19modules"]) for r in gi)
        g_line = ("Invasive means    A %+.2f     M %+.2f    ·    q₁₉ = %.4f" % (
            float(gi[0]["mean_epi_minus_stroma"]),
            float(gi[1]["mean_epi_minus_stroma"]),
            float(gi[0]["fdr_19modules"]),
        )).replace("-", "−")
        self.t(250, 394, g_line, 6.7, I, True)
        self.rec("2C", "gt", "region_scope=Invasive_SilvaABC_68_Pairs;module=A,M", "6 patients (68 pairs)",
                 "Epithelial_minus_Stromal", float(gi[0]["mean_epi_minus_stroma"]), g_line)

        vv = self.tables["vis"]
        vm = self.tables["vismean"]
        sec_order = ["Normal", "HSIL", "SCC", "ADC"]
        tot_spots = sum(int(get_row(vm, section=s)["n_spots"]) for s in sec_order)
        assert tot_spots == 4175 and len(vv) == tot_spots
        self.title(6, 415, "D", "Visium spot distributions")
        self.t(198, 415, f"GSE208654    /    {tot_spots:,} spots    ·    one section per tissue", 7.0, g)
        vis_axes = []
        for j, nm in enumerate(sec_order):
            r = get_row(vm, section=nm)
            p = sorted([s for s in vv if s["section"] == nm], key=lambda s: (float(s["Mac_Marker"]), float(s[M_COL])))
            assert len(p) == int(r["n_spots"])
            xp = 31 + j * 114
            rho_v = float(r["rho_MtxMac_Mac"])
            self.t(xp, 431, nm, 7.4, I, True)
            self.t(xp + 95, 431, f"ρ {rho_v:.3f}", 6.9, A, True, "right")
            self.rec("2D", "vismean", f"section={nm}", str(len(p)), "Spearman_M_vs_K", rho_v, f"ρ {rho_v:.3f}")
            z = self.ax(xp, 440, 95, 50)
            vis_axes.append(z)
            z.set(xlim=(-0.085, 3.25), ylim=(-0.05, 0.84))
            z.set_xticks([0, 1, 2, 3])
            z.set_yticks([0, 0.4, 0.8])
            if j == 0:
                z.set_ylabel("M")
            else:
                z.set_yticklabels([])
            xv = vals(p, "Mac_Marker")
            yv = vals(p, M_COL)
            h, _, _ = np.histogram2d(xv, yv, bins=(28, 20), range=[[0, 3.2], [0, 0.8]])
            den = h[np.minimum(27, (xv / 3.2 * 28).astype(int)), np.minimum(19, (yv / 0.8 * 20).astype(int))]
            o = np.argsort(den, kind="mergesort")
            z.scatter(xv[o], yv[o], c=den[o], s=3, lw=0,
                      cmap=cmap(["#ACC7D5", A, "#11355A"]),
                      norm=colors.LogNorm(vmin=1, vmax=den.max()), alpha=0.77, rasterized=True)
            self.t(xp + 48, 507, f"K    ·    {len(p):,} spots", 6.6, g, ha="center")
        self.finish([top, vis_axes])

    # --------------------------------------------------------------------------
    # Figure 3
    # --------------------------------------------------------------------------
    def fig3(self):
        self.page(3, 510)
        u = sorted(
            [v for v in self.tables["umap"] if v["donor_role"] == "HeldOut_Longitudinal4"],
            key=lambda r: (r["patient_id"], r["timepoint"], float(r["UMAP_1"]), float(r["UMAP_2"]), r["broad_lineage"]),
        )
        n_lcells = len(u)
        n_ldonors = len({r["patient_id"] for r in u})
        assert (n_ldonors, n_lcells) == (4, 47708)
        self.title(6, 11, "A", "Longitudinal single-cell profiles")
        self.t(237, 11, f"GSE297041    /    {n_ldonors} held-out donors     ·     {n_lcells:,} cells", 7.1, g)

        gr = [PAL_12[0], PAL_12[1], PAL_12[2], ("", "Other", "#CFD9E1")]
        tm = ["pre_RT", "on_RT_1", "on_RT_2"]
        labels = ["Baseline", "On RT 1", "On RT 2"]
        top = []
        mix = []
        visit_counts = collections.Counter((r["patient_id"], r["timepoint"]) for r in u)
        min_visit_key, min_visit_n = min(visit_counts.items(), key=lambda kv: kv[1])
        assert min_visit_key[1] == "on_RT_1" and min_visit_n == 150

        for j, tp in enumerate(tm):
            tab = [s for s in u if s["timepoint"] == tp]
            x = vals(tab, "UMAP_1")
            y = vals(tab, "UMAP_2")
            group = ids(tab, "broad_lineage")
            pds = ids(tab, "patient_id")
            xp = 10 + j * 156
            self.t(xp + 71, 27, labels[j] + f"    ·    {len(x):,}", 7.35, g, True, "center")
            z = self.ax(xp + 14, 32, 114, 114)
            top.append(z)
            self.atlas(z)
            z.scatter(x, y, c="#D5E0E5", s=0.77, lw=0, zorder=-2)
            ratios = []
            subjects = sorted(set(pds))
            for name, lab, c in gr[:3]:
                mask = group == name
                z.scatter(x[mask], y[mask], s=0.88, fc=c, alpha=0.80, lw=0, zorder=-1)
                h, ed, _ = np.histogram2d(x[mask], y[mask], bins=65, range=[[-18, 18], [-17.5, 18.5]])
                for d in (0, 1):
                    h = np.apply_along_axis(lambda b: np.convolve(b, np.exp(-np.arange(-4, 5) ** 2 / 3.0), mode="same"), d, h)
                z.contour(ed[:-1] + 18.0 / 65.0, ed[:-1] + 18.0 / 65.0 + 0.5, h.T, levels=[h.max() * 0.16], colors=[c], linewidths=0.65)
                ratios.append(float(np.mean([mask[pds == subj].mean() for subj in subjects])))
            mix.append(ratios + [1.0 - sum(ratios)])

        for xp, (name, lab, c) in zip([42, 145, 248, 355], gr):
            self.marker(xp, 156, c, "o", 6)
            self.t(xp + 6, 156, lab, 7.1, I)

        self.title(6, 179, "B", "Mean cell fractions")
        self.t(6, 194, "Four donors, equal weights at each visit", 6.9, g)
        vals1 = np.array(mix).T * 100.0
        mn_comb = vals1[1:3, :].sum(0)
        assert np.allclose(mn_comb, [8.18, 36.40, 36.52], atol=0.02)
        z = self.ax(34, 206, 157, 101)
        z.set_xlim(-0.23, 2.23)
        z.set_ylim(0, 100)
        z.set_yticks([0, 25, 50, 75, 100])
        z.set_xticks(range(3), labels)
        z.set_ylabel("Cells (%)")
        z.spines[:].set_visible(False)
        z.tick_params(length=0)
        start = np.zeros(3)
        for k_idx, (name, lab, c) in enumerate(gr):
            end = start + vals1[k_idx]
            xs = np.array([-0.22, 0.22, 0.78, 1.22, 1.78, 2.22])
            for segment in range(5):
                slc = slice(segment, segment + 2)
                z.fill_between(xs[slc], start.repeat(2)[slc], end.repeat(2)[slc], fc=colors.to_rgba(c, 0.88), lw=0)
            if k_idx:
                z.plot(xs, start.repeat(2), color="white", lw=0.65)
            for j in range(3):
                if k_idx == 0 or (k_idx in [1, 2] and vals1[k_idx, j] > 13):
                    z.text(j, (start[j] + end[j]) / 2.0, f"{vals1[k_idx, j]:.1f}", va="center", ha="center",
                           c=I if k_idx == 2 else "white", size=6.7, weight="bold")
            start = end
        mn_disp = f"Myeloid + neutrophil    {mn_comb[0]:.1f}% → {mn_comb[1]:.1f}% → {mn_comb[2]:.1f}%"
        self.t(6, 328, mn_disp, 6.7, I, True)
        self.t(6, 340, f"One on-RT 1 sample yielded only {min_visit_n} cells.", 6.7, g)
        self.rec("3B", "umap", "donor_role=HeldOut_Longitudinal4;lineage=myeloid+neutrophil", "4 donors (12 visits)",
                 "Equal_Weight_Donor_Percentage", mn_comb[1], mn_disp)

        late_all = self.tables["late"]
        coh_rank = {"GSE297041": 0, "GSE236738": 1, "OMIX": 2}
        tt = sorted(
            [s for s in late_all if s["eligible_ge20"] == "TRUE"],
            key=lambda r: (coh_rank[r["cohort"]], r["donor_code"]),
        )
        exc = [s for s in late_all if s["eligible_ge20"] == "FALSE"]
        n_elig, n_tot_don = len(tt), len(late_all)
        assert (n_elig, n_tot_don) == (7, 12)
        exc_epi = [int(s["nE1"]) for s in exc]
        min_exc_epi, max_exc_epi = min(exc_epi), max(exc_epi)
        assert (min_exc_epi, max_exc_epi) == (9, 17)

        self.title(224, 179, "C", "Last available paired samples")
        self.t(224, 194, f"{n_elig} of {n_tot_don} donors eligible    /    ≥20 cells per compartment", 6.95, g)
        ar = np.array([vals(tt, k) for k in ["dA", "dM", "dD", "dH"]]).T
        assert np.allclose(ar[:, 0] - ar[:, 1], ar[:, 2]) and np.all(ar[:, 2] < 0)
        z = self.ax(257, 219, 211, 88)
        self.tile(z, ar, list(ids(tt, "donor_code")), ["ΔA", "ΔM", "ΔD cross", "ΔH cross"], lim=1.85)
        c_sizes = [sum(1 for r in tt if r["cohort"] == c_nm) for c_nm in ("GSE297041", "GSE236738")]
        for div_y in (c_sizes[0] - 0.5, c_sizes[0] + c_sizes[1] - 0.5):
            z.axhline(div_y, c="white", lw=2.3)
        self.t(252, 316, "Mean", 6.7, g, True, "right")
        for j, v in enumerate(ar.mean(0)):
            self.t(257 + 211 / 4.0 * (j + 0.5), 316, f"{v:+.3f}".replace("-", "−"), 7.05, [A, M, D, K][j], True, "center")
        d_sum = get_row(self.tables["late_sum"], metric="dD")
        n_d_neg = int(d_sum["n_neg"])
        p_dcross = float(d_sum["exact_signflip_p"])
        q6_dcross = float(d_sum["fdr_q6_BH"])
        c_line = f"ΔD declined in {n_d_neg}/{n_elig}   ·   P = {p_dcross:.4f}    ·    q₆ = {q6_dcross:.4f}"
        self.t(224, 329, c_line, 6.9, I, True)
        self.t(224, 340, f"The other {len(exc)} had only {min_exc_epi}–{max_exc_epi} on-treatment epithelial cells.", 6.65, g)
        self.rec("3C", "late_sum", "metric=dD", f"{n_elig}/{n_tot_don} donors", "LastVisit_minus_Baseline",
                 float(d_sum["mean_delta"]), c_line)

        self.title(6, 363, "D", "Bulk biopsies")
        self.title(240, 363, "E", "Fixed-A comparators")
        bs = self.tables["bulk"]
        pairs = sorted(set(ids(bs, "case_id")))
        assert len(pairs) == 12
        self.t(6, 378, f"GSE297038    /    {len(pairs)} pairs   ·   SD24", 7.0, g)
        self.t(240, 378, "Adjusted intercepts    /    1,000 sets per scheme", 7.0, g)

        loo_sd24 = [r for r in self.tables["loo"] if r["scale_mode"] == "SD24" and r["orig_hat_h"] != "NA"]
        l_max = max(loo_sd24, key=lambda r: float(r["orig_hat_h"]))
        high = l_max["omitted_case"]
        hh = float(l_max["orig_hat_h"])
        Daxs = []
        for j, (k, name, c) in enumerate([("mTOR_Mtx_Div", "D", D), ("mTOR_MacMarker_Div", "H", K), (A_COL, "A", A), (M_COL, "M", M)]):
            xs = 26 + 52 * j
            z = self.ax(xs, 404, 42, 68)
            Daxs.append(z)
            z.set(xlim=(-0.48, 1.48), ylim=(-2.75, 2.1))
            z.spines[:].set_visible(False)
            z.set_xticks([0, 1], ["Pre", "3w"])
            z.axhline(0, ls=":", lw=0.62, c=sl)
            z.tick_params(length=0, pad=1.7)
            z.set_yticks([-2, -1, 0, 1, 2])
            if j == 0:
                z.set_ylabel("Score", labelpad=1)
            else:
                z.set_yticklabels([])
            mat = np.array([[float(get_row(bs, case_id=p, time=tp)[k]) for tp in ["preRT", "3weeks"]] for p in pairs])
            d_mu = float(np.mean(mat[:, 1] - mat[:, 0]))
            disp_d = f"{d_mu:+.2f}".replace("-", "−")
            self.t(xs + 21, 393, name + "   " + disp_d, 6.9, c, True, "center")
            self.rec("3D", "bulk", f"score={k}", "12 pairs (SD24)", "3weeks_minus_preRT", d_mu, f"{name} {disp_d}")
            for b_tp in (0, 1):
                yy = np.linspace(-2.7, 2.07, 120)
                v = smooth(mat[:, b_tp], yy, 0.22)
                z.fill_betweenx(yy, b_tp, b_tp + (0.445 if b_tp else -0.445) * v / v.max(), fc=c, alpha=0.27)
                z.scatter([b_tp] * len(pairs), mat[:, b_tp], s=6, ec="white", fc=c, lw=0.33, zorder=3)
            for p, vs in zip(pairs, mat):
                hi = p == high
                z.plot([0, 1], vs, c=Y if hi else "#A9BBCA", lw=1.15 if hi else 0.47,
                       ls="--" if hi else "-", zorder=5 if hi else 2)
            z.plot([0, 1], mat.mean(0), lw=1.15, c=I, zorder=4)
        self.t(6, 497, "Solid   mean", 6.65, I, True)
        self.t(74, 497, f"Dashed   {high[-6:]}   ·   h = {hh:.3f}", 6.65, Y, True)

        reg = self.tables["reg"]
        ds = self.tables["dist"]
        reg_D = get_row(reg, model_formula="Delta_mTOR_Mtx_Div ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker")
        reg_direct = get_row(reg, model_formula="Delta_D_minus_MeanNN1000 ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker")
        alpha = float(reg_D["intercept_estimate"])
        z = self.ax(282, 397, 111, 45)
        z.set(xlim=(-1.4, -0.32), ylim=(0, 2.2))
        z.set_xticks([-1.3, -1.0, -0.7, -0.4])
        z.set_yticks([1.42, 0.39], ["NN20", "Uniform"])
        z.spines["left"].set_visible(False)
        z.tick_params(axis="y", length=0)
        for j, l_sch in enumerate(["6D-NN20", "Uniform"]):
            tb = [r for r in ds if r["scheme"] == l_sch + " Fixed-A (D*)"]
            assert len(tb) == 1000
            x = np.linspace(-1.4, -0.32, 240)
            v = smooth(vals(tb, "intercept"), x, 0.023)
            base = 1.18 - j
            c = [A, D][j]
            z.fill_between(x, base, base + 0.85 * v / v.max(), fc=c, alpha=0.36)
            z.plot(x, base + 0.85 * v / v.max(), color=c, lw=0.9)
            for k_m, method in enumerate(["ols_p", "hc3_p"]):
                xp = 416 + k_m * 39
                if j == 0:
                    self.t(xp, 393, method[:3].upper(), 6.75, g, True, "center")
                cnt_sig = int((vals(tb, method) < 0.05).sum())
                self.t(xp, 413 + 20 * j, str(cnt_sig), 7.4, c, True, "center")
        z.axvline(alpha, c=M, lw=1.15, ls="--")
        e_l1 = ("D   %.3f    ·    OLS P = %.4f    ·    HC3 P = %.3f" % (
            alpha, float(reg_D["ols_p_twosided"]), float(reg_D["hc3_t_p_twosided"]),
        )).replace("-", "−")
        e_l2 = ("Direct D − mean NN20    %+.3f    ·    HC3 P = %.3f" % (
            float(reg_direct["intercept_estimate"]), float(reg_direct["hc3_t_p_twosided"]),
        )).replace("-", "−")
        self.t(240, 466, e_l1, 6.9, M, True)
        self.t(240, 482, e_l2, 6.75, I, True)
        self.t(240, 497, "Counts at right denote comparator tests with P < 0.05.", 6.65, g)
        self.rec("3E", "reg", "model_formula=Delta_D_minus_MeanNN1000 ~ 1 + Delta_Mac_Marker + Delta_Epi_Marker",
                 "12 pairs (df=9)", "Conditional_Intercept", float(reg_direct["intercept_estimate"]), e_l2)
        self.finish([top, Daxs])

    # --------------------------------------------------------------------------
    # Figure 5
    # --------------------------------------------------------------------------
    def fig5(self):
        self.page(5, 493)
        labels = ["quanTIseq", "CIBERSORT", "CIBERSORT-ABS", "xCell"]
        targets = ["Macrophage M2_" + p.upper() for p in labels]
        tb = self.tables["nulls2493"]
        row_M = get_row(tb, set_id="M")
        row_K = get_row(tb, set_id="K")
        null_rows = [r for r in tb if r["set_id"].startswith("StrictSet_")]
        assert len(tb) == 2495 and len(null_rows) == 2493

        b = self.tables["boot"]
        m = self.tables["m2"]
        self.title(6, 11, "A", "M2 score benchmarks")
        self.title(265, 11, "B", "Paired differences")
        self.t(6, 28, "TCGA    /    289 patients   ·   purity-adjusted ranks", 7.0, g)
        self.t(265, 28, "3,000 patient resamples    /    Bonferroni intervals", 7.0, g)
        for xp, lab, c, sh in [
            (11, "M", M, "o"), (49, "K", K, "s"),
            (92, f"{len(null_rows):,} matched sets", "#5C9CA4", "s"),
            (270, "M − K", K, "s"), (345, "M − mean of 127 sets", A, "o"),
        ]:
            self.marker(xp, 43, c, sh, 5.7)
            self.t(xp + 7, 43, lab, 7.0, c, True)
        z = self.ax(79, 56, 165, 100)
        w = self.ax(283, 56, 180, 100)
        for zz, xt, xl in [(z, np.arange(0, 0.81, 0.2), (-0.03, 0.83)), (w, [-0.6, -0.4, -0.2, 0, 0.1], (-0.615, 0.113))]:
            zz.set(xlim=xl, ylim=(-0.46, 3.68))
            zz.set_xticks(xt)
            zz.set_axisbelow(True)
            zz.grid(axis="x", lw=0.5, c=grid)
            zz.spines["left"].set_visible(False)
            zz.tick_params(axis="y", length=0, pad=5)
        z.set_yticks(range(3, -1, -1), labels)
        w.set_yticks([])
        w.axvline(0, c=sl, lw=0.9)
        for j, k in enumerate(targets):
            v_m = float(row_M[k])
            v_k = float(row_K[k])
            v_null = vals(null_rows, k)
            row = get_row(m, scheme="Strict100k_2493_Purity289", deconv_output=k)
            assert np.allclose([v_m, v_k, v_null.mean()], [float(row[s]) for s in ["rho_M", "rho_K", "null_mean"]], atol=1e-10)
            base = 2.84 - j
            x = np.linspace(-0.017, 0.81, 360)
            y = smooth(v_null, x, 0.010)
            y = base + 0.76 * y / y.max()
            z.fill_between(x, base, y, fc="#9CCFCE", alpha=0.74)
            z.plot(x, y, c=E, lw=0.85)
            z.scatter(v_m, base, fc=M, s=35, lw=0.65, ec="white", zorder=4)
            z.scatter(v_k, base, fc=K, s=30, marker="s", lw=0.65, ec="white", zorder=4)
            self.rec("5A", "m2", f"scheme=Strict100k_2493_Purity289;deconv_output={k}", "289 patients; 2,493 sets",
                     "Partial_Spearman_rho_M", v_m, f"M={v_m:.3f};null_mean={v_null.mean():.3f}")
            for ii, (prefix, c, mark) in enumerate([("M_minus_K__", K, "s"), ("M_minus_Strict127Mean__", A, "o")]):
                r = get_row(b, n="289", purity_adjusted="TRUE", contrast_id=prefix + k)
                h = 3.19 - j - 0.35 * ii
                lo_b, hi_b, est_b = float(r["bonf4_low"]), float(r["bonf4_high"]), float(r["estimate"])
                w.plot([lo_b, hi_b], [h, h], lw=1.22, c=c)
                w.scatter(est_b, h, s=24, marker=mark, c=c, ec="white", lw=0.6, zorder=4)
                if ii == 1:
                    self.rec("5B", "boot", f"n=289;contrast_id={prefix + k}", "289 patients (3,000 boot)",
                             "Delta_Partial_Spearman", est_b, f"{est_b:+.3f} [{lo_b:+.3f},{hi_b:+.3f}]")
        z.set_xlabel("Partial Spearman ρ")
        w.set_xlabel("Difference in partial ρ")

        self.title(6, 201, "C", "Families of tests")
        self.title(227, 201, "D", "Immune axes after adjustment for K")
        self.t(6, 216, "Two-sided empirical BH q values", 7.0, g)
        for xp, lab, c, sh in [(231, "M  (46)", M, "o"), (303, "M41", Y, "^"), (351, "NN20 central 95%", sl, "s")]:
            self.marker(xp, 216, c, sh)
            self.t(xp + 6, 216, lab, 6.8, c, True)
        a = self.ax(68, 247, 136, 87)
        a.axis("off")
        a.set_xlim(-0.5, 3.5)
        a.set_ylim(-0.5, 3.5)
        fam = ["NN20_1000_Raw302", "Strict100k_2493_Purity289"]
        self.t(101, 231, "NN20    302", 6.8, E, True, "center")
        self.t(171, 231, "Strict    289", 6.8, A, True, "center")
        for ii in range(4):
            self.t(85 + ii * 34, 241, ["q₄", "q₃₇"][ii % 2], 6.9, g, False, "center")
        for j, k in enumerate(targets):
            self.t(63, 247 + (j + 0.5) * 87 / 4.0, labels[j], 6.6, g, False, "right")
            for ii in range(4):
                q_col = ["q4_BH", "q37_BH"][ii % 2]
                q = float(get_row(m, scheme=fam[ii // 2], deconv_output=k)[q_col])
                col = [E, A][ii // 2]
                a.add_patch(Rectangle((ii - 0.48, 3 - j - 0.47), 0.96, 0.94,
                                      fc=colors.to_rgba(col, 1.0 if q < 0.05 else max(0.045, 0.4 * (-np.log10(q)))),
                                      ec="none"))
                a.text(ii, 3 - j, f"{q:.3f}", c="white" if q < 0.05 else I, va="center", ha="center",
                       weight="bold" if q < 0.05 else "normal", size=6.95)
                if ii == 3:
                    self.rec("5C", "m2", f"scheme={fam[1]};deconv_output={k};col={q_col}", "289 patients; 37 outputs",
                             "TwoSided_Empirical_BH", q, f"{q:.3f}")
        self.t(6, 348, "Raw ranks at left, purity-adjusted at right.", 6.8, g)
        self.t(6, 360, "Solid cells    q < 0.05", 6.8, g)

        pans = self.tables["pan"]
        pan_spec = [
            ("IL8_21978456", "IL-8"),
            ("Neutrophils", "Neutrophils"),
            ("GRANS_PCA_16704732", "GRANS"),
            ("TGFB_score_21050467", "TGF-β"),
            ("IFNG_score_21050467", "IFN-γ"),
            ("CSF1_response", "CSF1"),
            ("Macrophages.M1", "Pan M1"),
            ("Macrophages.M2", "Pan M2"),
        ]
        n_pan = int(get_row(pans, pan_immune_axis="IL8_21978456")["n"])
        assert n_pan == 298
        z2 = self.ax(289, 235, 101, 100)
        z2.set(ylim=(-0.5, 7.5), xlim=(-0.48, 0.46))
        z2.set_yticks(range(7, -1, -1), [x[1] for x in pan_spec])
        z2.spines["left"].set_visible(False)
        z2.tick_params(axis="y", length=0, pad=4)
        z2.set_xticks([-0.4, 0, 0.4])
        z2.axvline(0, lw=0.75, c=sl, ls=":")
        z2.set_xlabel(f"Spearman ρ    ·    n = {n_pan}", labelpad=1)
        self.t(434, 228, "q₈    NN / Uniform", 6.7, I, True, "center")
        for j, (ax_key, ax_lbl) in enumerate(pan_spec):
            p = get_row(pans, pan_immune_axis=ax_key)
            y = 7 - j
            u_v = float(p["rho_M_given_K_298fit"])
            v_v = float(p["rho_M41_NoInflam5_298fit"])
            z2.plot([float(p["nn1000_q025"]), float(p["nn1000_q975"])], [y, y], lw=3.7, c="#C9D8E1")
            z2.plot([u_v, v_v], [y + 0.225, y - 0.225], lw=0.82, c=g)
            z2.scatter(u_v, y + 0.225, marker="o", s=23, c=M, lw=0.4, ec="white", zorder=5)
            z2.scatter(v_v, y - 0.225, marker="^", s=22, c=Y, lw=0.4, ec="white", zorder=5)
            for kk, pr in enumerate(["nn", "unif"]):
                q = float(p[pr + "1000_q8_onesided_BH"])
                self.t(414 + kk * 38, 235 + (j + 0.5) * 12.5, f"{q:.3f}", 6.8, A if q < 0.05 else I, q < 0.05, "center")
            if j < 3:
                self.rec("5D", "pan", f"pan_immune_axis={ax_key}", "298 patients", "K_residualized_Spearman",
                         u_v, f"M={u_v:.3f};M41={v_v:.3f};q8_NN={float(p['nn1000_q8_onesided_BH']):.3f}")

        self.title(6, 382, "E", "Purity and expression correlates")
        self.t(259, 382, "Unadjusted Spearman ρ    /    RNA proxies for 3q", 6.95, g)
        pu = self.tables["pur"]
        keys = ["rho_ABSOLUTE_purity", "rho_Hypoxia_NoOverlap", "rho_PIK3CA_raw",
                "rho_3q_7gene_raw", "rho_3q_6gene_NoPIK3CA_raw", "rho_strict3q26_4gene_raw"]
        mod_rows = [A_COL, "mTOR_Glyco5", "mTOR_Lipo8", M_COL, "Mac_Marker"]
        dat = np.array([[float(get_row(pu, module=k)[col]) for col in keys] for k in mod_rows])
        z3 = self.ax(52, 409, 282, 76)
        self.tile(z3, dat, ["A", "Glyco5", "Lipo8", "M", "K"],
                  ["Purity", "Hypoxia", "PIK3CA", "3q · 7", "3q · 6", "3q · 4"], lim=0.80, fs=7.1)
        z3.axvline(0.5, c="white", lw=3.0)
        z3.axhline(2.5, c="white", lw=2.55)
        self.cb(355, 410, 103, div, "−0.80", "+0.80", "ρ")
        r_a_pur = get_row(pu, module=A_COL)
        n_abs_p = int(r_a_pur["n_absolute"])
        n_rna_p = int(r_a_pur["n_tcga"])
        for j, lab in enumerate([f"Purity    {n_abs_p} patients", f"RNA    {n_rna_p} patients",
                                 "6 genes omit PIK3CA.", "4 genes map to 3q26."]):
            self.t(355, 440 + 12 * j, lab, 6.95, g)
        self.rec("5E", "pur", "module=mTORC1_MetabCore;col=rho_Hypoxia_NoOverlap", f"{n_rna_p} patients",
                 "Unadjusted_Spearman", float(r_a_pur["rho_Hypoxia_NoOverlap"]), f"{float(r_a_pur['rho_Hypoxia_NoOverlap']):+.2f}")
        self.finish([[z, w]])

    # --------------------------------------------------------------------------
    # Supplementary Figures S1, S2, S3 -> Additional file 8
    # --------------------------------------------------------------------------
    def stitle(self, idx: int, lab: str):
        self.t(6, 11, "S" + str(idx), 12.0, A, True)
        self.t(35, 11, lab, 10.0, I, True)

    def fig_s1(self, pdf):
        self.page("S1", 506)
        self.stitle(1, "Gene mapping, tissue context and synthetic bulk profiles")
        self.title(6, 37, "A", "Enrichment under ten mapping rules")
        self.t(266, 37, "Six panels in each direction    ·    q₁₂ within rule", 7.0, g)
        org = self.tables["ora"]
        bg_spec = [
            ("Conditional_CandidateABC_1257", "Conditional  ·  candidates"),
            ("LegacyCandidateFG_AllMapped_11974", "Historical foreground"),
            ("R3_Intersected_BaseMeanGe25_No1toManyMouse_10661", "Intersect  ·  no 1-to-many"),
            ("R3_Intersected_BaseMeanGe25_NoConflict_10748", "Intersect  ·  no conflicts"),
            ("SingleTable_AllMapped_11974", "Unified  ·  all mapped"),
            ("SingleTable_BaseMeanGe25_10748", "Unified  ·  mean ≥25"),
            ("SingleTable_BaseMeanGe25_No1toMany_10661", "Mean ≥25  ·  no 1-to-many"),
            ("SingleTable_BaseMeanGe25_No1toMany_NoZNF850_10660", "No 1-to-many or ZNF850"),
            ("SingleTable_BaseMeanGe25_NoZNF850_10747", "Mean ≥25  ·  no ZNF850"),
            ("SingleTable_ObservedUnion_Unique_All5Padj_10654", "Strict  ·  all five tests"),
        ]
        assert len({x[1] for x in bg_spec}) == 10, "S1A background labels must be 10 distinct strings"
        keys = ["Mito_Lysosome_Perox", "AA_1C_Glutathione_ISR", "Innate_Inflammasome_Ion",
                "mTORC1_NutrientSensing", "CellCycle_Mitosis_DDR", "ECM_CAF_TGFb_Wnt"]
        z = self.ax(178, 74, 219, 118)
        z.set(xlim=(-0.5, 12.5), ylim=(9.5, -0.5))
        z.axis("off")
        for j, l in enumerate(["Induced", "Repressed"]):
            self.t(228 + 118 * j, 53, l, 7.5, [M, E][j], True, "center")
            for i, lab in enumerate(["Mit", "AA", "Imm", "NS", "CC", "ECM"]):
                self.t(178 + 219 / 13.0 * (i + 0.5 + j * 7), 66, lab, 6.5, g, False, "center")
        for xp, l in [(8, "Foreground / background"), (149, "Genes"), (409, "NS up   q₁₂")]:
            self.t(xp, 66, l, 6.75, g, True, ha="center" if xp == 149 else "left")
        for i, (b_key, b_lbl) in enumerate(bg_spec):
            v = 74 + (i + 0.5) * 11.8
            r0 = get_row(org, background_scheme=b_key, pathway=keys[0])
            self.t(8, v, b_lbl, 6.9, I)
            self.t(164, v, f"{int(r0['N_background']):,}", 6.85, g, False, "right")
            if i % 2 == 0:
                z.axhspan(i - 0.5, i + 0.5, fc=pale, lw=0)
            for j, tag in enumerate(["Up", "Down"]):
                for k_idx, nm in enumerate(keys):
                    r = get_row(org, background_scheme=b_key, pathway=nm)
                    q = float(r["fdr_" + tag + "_12joint"])
                    col = M if j == 0 else E
                    size = 5.0 + 68.0 * min(1.0, -np.log10(q) / 12.0)
                    z.scatter(j * 7 + k_idx, i, s=size, fc=col if q < 0.05 else "white",
                              ec=col if q < 0.05 else sl, lw=0.55)
                    if k_idx == 3 and j == 0:
                        disp_q = f"{q:.5g}"
                        self.t(409, v, disp_q, 6.75, Y if q >= 0.05 else I, True)
                        self.rec("S1A", "ora", f"background_scheme={b_key};pathway=mTORC1_NutrientSensing;dir=Up",
                                 r["N_background"], "BH_q12", q, disp_q)
        self.t(7, 204, "Dot area increases with −log₁₀(q₁₂), capped at 12. Open dots have q₁₂ ≥ 0.05. NS denotes nutrient sensing.", 6.8, g)

        self.title(6, 229, "B", "Visium spot correlations")
        self.title(235, 229, "C", "Stage ranks for epithelial A")
        vm = self.tables["vismean"]
        sec_order = ["Normal", "HSIL", "SCC", "ADC"]
        vm_ordered = [get_row(vm, section=s) for s in sec_order]
        arr = np.array([vals(vm_ordered, k) for k in ["rho_MtxMac_Mac", "rho_MtxMac_Epi", "rho_MtxEpi_Epi", "rho_mTORMetab_Epi"]])
        z1 = self.ax(64, 260, 146, 69)
        self.tile(z1, arr, ["M vs K", "M vs Epi", "Epi31 vs Epi", "A vs Epi"], sec_order, 0.75, fs=6.9)
        self.t(7, 342, f"One section per tissue   ·   {sum(int(r['n_spots']) for r in vm_ordered):,} spots", 6.8, g)

        st = self.tables["stg"]
        a = []
        stg_specs = [
            ("GSE208653", 0, "GSE208653 ({n}) · F13"),
            ("GSE208653", 1, "GSE208653 ({n}) · F10"),
            ("OMIX001005_baseline", 0, "OMIX ({n})  ·  F13"),
            ("OMIX001005_NoNormals10", 1, "OMIX ({n})  ·  F10"),
        ]
        row_lbls = []
        for coh_k, fam_i, tmpl in stg_specs:
            r = get_row(st, cohort=coh_k, lineage="Epithelial", module=A_COL)
            q_field = ["q24_primary_OM13_family", "q24_sensitivity_OM10_family"][fam_i]
            vals_row = [float(r[ck]) for ck in ["spearman_rho", "p_value", "exact_tied_perm_p", q_field]]
            a.append(vals_row)
            row_lbls.append(tmpl.format(n=int(r["n"])))
            self.rec("S1C", "stg", f"cohort={coh_k};lineage=Epithelial;module={A_COL};fam={q_field}",
                     r["n"], "Stage_Spearman", vals_row[0], f"rho={vals_row[0]:.3f};P_exact={vals_row[2]:.3f};q24_asym={vals_row[3]:.3f}")
        z2 = self.ax(323, 260, 146, 69)
        z2.axis("off")
        for j, l in enumerate(["ρ", "P asym.", "P exact", "q₂₄"]):
            self.t(323 + (j + 0.5) * 36.5, 252, l, 6.55, g, True, "center")
        for i, l in enumerate(row_lbls):
            y = 260 + (i + 0.5) * 69 / 4.0
            self.t(238, y, l, 6.75, I)
            for j, val in enumerate(a[i]):
                z2.add_patch(Rectangle((j / 4.0, 0.75 - i / 4.0), 0.245, 0.24,
                                       fc=colors.to_rgba(A, val * 0.23) if j == 0 else pale,
                                       ec="none", transform=z2.transAxes))
                self.t(323 + (j + 0.5) * 36.5, y, f"{val:.3f}", 6.8, A if j == 0 else I, j == 0, "center")
        self.t(235, 342, "F13 / F10   OMIX units in family   ·   q₂₄ uses asymptotic P", 6.55, g)

        self.title(6, 368, "D", "Synthetic bulk decomposition")
        self.t(213, 368, "Within common support    /    change in log₂(mixed CPM + 1)", 7.0, g)
        syn = self.tables["syn"]
        dat = []
        syn_rlbls = []
        for ch, ch_short in [("GSE297041_heldout_exclusive", "GSE297041"), ("GSE236738_CCRT_exclusive", "GSE236738")]:
            for ss, ss_short in [("mTOR_Mtx_Div", "D"), ("mTOR_MacMarker_Div", "H")]:
                rr = get_row(syn, cohort=ch, module=ss)
                p = [float(rr["mean_" + k]) for k in [
                    "FixedBaselineWeights", "FixedBaselineProfiles", "Interaction",
                    "Shapley_Intrinsic", "Shapley_Composition", "Total_CommonSupport",
                ]]
                assert abs(sum(p[:3]) - p[-1]) < 1e-8 and abs(sum(p[3:5]) - p[-1]) < 1e-8
                dat.append(p)
                syn_rlbls.append(f"{ch_short}   {int(rr['n_patients'])}   ·   {ss_short}")
                self.rec("S1D", "syn", f"cohort={ch};module={ss}", rr["n_patients"], "Synthetic_Bulk_Shapley",
                         p[-1], f"Intr={p[3]:+.2f};Comp={p[4]:+.2f};Tot={p[5]:+.2f}")
        z3 = self.ax(116, 411, 351, 64)
        self.tile(z3, dat, syn_rlbls, ["Profile", "Fraction", "Interaction", "Profile", "Fraction", "Total"], lim=2.0, fs=7.25)
        for v in [2.5, 4.5]:
            z3.axvline(v, c="white", lw=3.5)
        z3.axhline(1.5, c="white", lw=2.0)
        for xp, l in [(203, "Three components"), (350, "Shapley allocation"), (439, "Net")]:
            self.t(xp, 388, l, 7.1, A, True, "center")
        self.t(7, 491, "The first three entries and the two Shapley entries separately sum to the net change before rounding.", 6.8, g)
        self.finish([[z1, z2]], pdf_pages=pdf)

    def fig_s2(self, pdf):
        self.page("S2", 496)
        self.stitle(2, "Influence of individual biopsy pairs and matched cell subtypes")
        self.title(6, 37, "A", "Leave-one-pair-out analysis")
        self.title(263, 37, "B", "Covariate support")
        self.t(6, 54, "SD24    /    1,000 fixed-A NN20 sets", 7.0, g)
        self.t(263, 54, "Twelve bulk biopsy pairs    ·    origin marked +", 7.0, g)
        tab = sorted(
            [r for r in self.tables["loo"] if r["scale_mode"] == "SD24"],
            key=lambda r: (-float(r["orig_hat_h"]), r["omitted_case"]) if r["omitted_case"] != "NONE" else (-9.0, ""),
        )
        assert len(tab) == 13
        for j, (x, l) in enumerate(zip([7, 65, 103, 146, 185, 228], ["Omit", "h", "OLS", "HC3", "Origin", "P direct"])):
            self.t(x, 73, l, 6.95, g, True, "left" if not j else "center")
        z = self.ax(83, 81, 82, 182)
        z.set(xlim=(0, 2), ylim=(0, 13))
        z.axis("off")
        for i, r in enumerate(tab):
            y = 81 + (i + 0.5) * 14
            inside = r["origin_in_dK_dE_hull"] == "TRUE"
            main = i == 0
            id0 = r["omitted_case"][-6:]
            self.t(7, y, "All 12" if main else id0, 7.0, Y if not inside else I, i < 4)
            self.t(65, y, "–" if main else f"{float(r['orig_hat_h']):.3f}", 6.6, g, False, "center")
            for k_idx, l in enumerate(["OLS", "HC3"]):
                cnt = int(r["FixedA_NN20_" + l + "_lt05"])
                z.add_patch(Rectangle((k_idx + 0.012, 12 - i + 0.026), 0.976, 0.948,
                                      fc=colors.to_rgba([D, M][k_idx], 0.06 + 0.94 * cnt / 1000.0), ec="none"))
                self.t(103 + 43 * k_idx, y, f"{cnt:,}", 6.85, "white" if cnt > 535 else I, True, "center")
            self.t(185, y, "In" if inside else "Out", 6.85, A if inside else Y, not inside, "center")
            self.t(228, y, f"{float(r['p_hc3_D_minus_meanDstar']):.3f}", 6.85, g, False, "center")
            if i < 4:
                self.rec("S2A", "loo", f"scale_mode=SD24;omitted_case={r['omitted_case']}", r["n_pairs"],
                         "Direct_D_minus_MeanDstar_HC3_P", float(r["p_hc3_D_minus_meanDstar"]),
                         f"OLS={r['FixedA_NN20_OLS_lt05']};HC3={r['FixedA_NN20_HC3_lt05']};hull={r['origin_in_dK_dE_hull']}")
        self.t(6, 276, "OLS / HC3   number of sets with P < 0.05", 6.8, g)
        self.t(6, 288, "P direct   HC3 test of ΔD minus mean ΔD*", 6.8, g)

        z = self.ax(297, 76, 164, 165)
        b = self.tables["bulk"]
        ps = sorted(set(ids(b, "case_id")))
        uv = np.array([
            [float(get_row(b, case_id=p, time="3weeks")[k]) - float(get_row(b, case_id=p, time="preRT")[k])
             for k in ["Mac_Marker", "Epi_Marker"]]
            for p in ps
        ])
        h = convex_hull_2d(uv)
        assert len(h) == 4, f"Expected 4 convex-hull vertices, got {len(h)}"
        self.extra_qa["figs2b_hull_vertex_count"] = int(len(h))
        z.fill(*h.T, fc="#E4F2F2", ec=A, lw=0.93)
        z.set(xlim=(-2.67, 3.28), ylim=(-2.9, 2.44))
        z.set_xticks([-2, -1, 0, 1, 2, 3])
        z.set_yticks([-2, -1, 0, 1, 2])
        z.set_xlabel("ΔK    ·    macrophage markers")
        z.set_ylabel("ΔE    ·    epithelial markers")
        z.axvline(0, c=sl, lw=0.52, ls=":")
        z.axhline(0, c=sl, lw=0.52, ls=":")
        z.scatter(*uv.T, c=D, ec="white", s=28, lw=0.65, zorder=4)
        z.scatter(0, 0, marker="+", s=66, lw=1.55, c=M, zorder=6)
        for k_id, loc in [("854828", (1.12, 2.10)), ("852395", (-2.04, -0.89)), ("857890", (1.45, -2.64)), ("856882", (2.66, -0.76))]:
            pt = uv[[p[-6:] == k_id for p in ps]][0]
            assert np.any(np.all(np.isclose(h, pt), axis=1)), f"Pair {k_id} must be an exact convex-hull vertex!"
            loo_r = [r for r in tab if r["omitted_case"].endswith(k_id)][0]
            leaves_out = loo_r["origin_in_dK_dE_hull"] == "FALSE"
            c = Y if leaves_out else A
            z.scatter(*pt, s=35, ec="white", fc=c, lw=0.65, zorder=5)
            z.text(*loc, k_id, c=c, ha="center", va="center", weight="bold", size=6.7)
        self.t(263, 276, "All four labeled pairs are hull vertices.", 6.8, I, True)
        self.t(263, 288, "Omitting either amber pair excludes the origin.", 6.8, g)

        self.title(6, 316, "C", "Within-subtype changes")
        self.t(210, 316, "Matched donors    /    ≥20 cells per visit    ·   log₂(CPM + 1)", 7.0, g)
        sub_tb = self.tables["sub"]
        sub_spec = [
            ("GSE236738", "macrophage", "Macrophage"),
            ("GSE236738", "monocyte", "Monocyte"),
            ("GSE236738", "dendritic", "Dendritic"),
            ("GSE236738", "neutrophil", "Neutrophil"),
            ("GSE297041_onRT2_vs_preRT", "Cluster3_inflammatory_myeloid", "Inflammatory  ·  3"),
            ("GSE297041_onRT2_vs_preRT", "Cluster5_MRC1_C1QC_macrophage", "MRC1 / C1QC  ·  5"),
        ]
        sub_rows = [get_row(sub_tb, cohort=c_k, subtype=st_k) for c_k, st_k, _ in sub_spec]
        za = self.ax(170, 347, 153, 114)
        self.tile(za, np.array([vals(sub_rows, "mean_dM"), vals(sub_rows, "mean_dK")]).T, [""] * 6, ["Mean ΔM", "Mean ΔK"], lim=1.2, fs=7.45)
        for xp, n_lbl in [(8, "Cohort"), (70, "Subtype"), (151, "n"), (370, "M increased"), (438, "K increased")]:
            self.t(xp, 339, n_lbl, 6.8, g, True, "left" if xp < 100 else "center")
        for i, (r, (_, st_k, disp_lbl)) in enumerate(zip(sub_rows, sub_spec)):
            n = int(r["n_paired_donors"])
            y = 347 + (i + 0.5) * 19
            if i in [0, 4]:
                self.t(8, y, r["cohort"].split("_")[0], 6.95, E, True)
            self.t(70, y, disp_lbl, 6.85, I)
            self.t(151, y, str(n), 7.0, g, False, "center")
            for j, k_up in enumerate(["n_M_up", "n_K_up"]):
                inc = int(r[k_up])
                x = 364 + j * 68
                for ix in range(n):
                    self.marker(x + (ix - (n - 1) / 2.0) * 8 - 6, y, [M, K][j] if ix < inc else grid, "o", 6.45)
                self.t(x + 10, y, f"{inc}/{n}", 6.8, g)
            self.rec("S2C", "sub", f"cohort={r['cohort']};subtype={st_k}", str(n), "OnTx_minus_PreTx_dM",
                     float(r["mean_dM"]), f"dM={float(r['mean_dM']):+.2f} ({r['n_M_up']}/{n})")
        za.axhline(3.5, c="white", lw=3.0)
        self.t(7, 480, "Rows show matched subtypes. Dots count increases within each score independently. The single neutrophil pair is descriptive.", 6.7, g)
        self.finish(pdf_pages=pdf)

    def fig_s3(self, pdf):
        self.page("S3", 487)
        self.stitle(3, "Reliability, expression correlates and clinical reference distributions")
        self.title(6, 37, "A", "Split-half reliability")
        self.title(248, 37, "B", "Glyco5 minus Lipo8")
        self.t(6, 53, "Median Spearman ρ    /    three bulk cohorts", 6.9, g)
        self.t(248, 53, "Purity-adjusted Δρ    /    n = 289    ·    10,000 resamples", 6.9, g)
        rel = self.tables["rel"]
        keys = ["Mac_Marker", "mTOR_MacMarker_Div", M_COL, "mTOR_Mtx_Div", "Mtx_Epi",
                A_COL, "mTOR_Lipo8", "mTOR_Glyco5", "Legacy_Up54_Minus_Down43", "Legacy_NonISR_UpMinusDown83"]
        labs = ["K", "H", "M", "D", "Epi31", "A", "Lipo8", "Glyco5", "Up − Down 97", "Non-ISR 83"]
        cohorts_3 = ["TCGA", "GSE44001", "GSE151666"]
        dat = np.array([[float(get_row(rel, module=k)[p + "_split_half"]) for p in cohorts_3] for k in keys])
        z = self.ax(66, 80, 161, 136)
        self.tile(z, dat, labs, cohorts_3, 1.0, num=False, cm=cmap(["#FDFBF6", "#F1F6F6", "#BDE5E1", "#369D9D", "#083F5C"]))
        for (i, j), v in np.ndenumerate(dat):
            z.text(j, i, f"{v:.3f}", color="white" if v > 0.54 else I, va="center", ha="center",
                   fontsize=6.95, weight="bold")
        z.axhline(7.5, c="white", lw=2.0)
        for k_chk in ("Mtx_Mac", "Legacy_NonISR_UpMinusDown83", "Legacy_Up54_Minus_Down43"):
            rr = get_row(rel, module=k_chk)
            self.rec("S3A", "rel", f"module={k_chk}", "303/300/68", "SplitHalf_Spearman_TCGA_44001_151666",
                     float(rr["TCGA_split_half"]),
                     f"{float(rr['TCGA_split_half']):.3f}/{float(rr['GSE44001_split_half']):.3f}/{float(rr['GSE151666_split_half']):.3f}")

        z1 = self.ax(314, 80, 149, 136)
        comp_tb = self.tables["comp"]
        comp_spec = [
            ("Hypoxia_NoOverlap", "Hypoxia X9"),
            ("PIK3CA_mRNA", "PIK3CA"),
            ("amp3q_Proxy7", "3q · 7 genes"),
            ("amp3q_NoPIK3CA6", "3q · 6 genes"),
            ("amp3q_Strict3q26_4", "3q · 4 genes"),
            ("Direct_Strict3q26_4_minus_NoPIK3CA6", "Direct Δ4 − Δ6"),
        ]
        z1.set(xlim=(-0.49, 0.69), ylim=(-0.6, 5.6))
        z1.set_yticks(range(5, -1, -1), [x[1] for x in comp_spec])
        z1.tick_params(axis="y", length=0, pad=4)
        z1.set_xticks([-0.4, -0.2, 0.0, 0.2, 0.4, 0.6])
        z1.spines["left"].set_visible(False)
        z1.axvline(0, c=sl, lw=0.75, ls="--")
        z1.axhspan(-0.51, 0.48, fc=pale, lw=0)
        for i, (ref_k, _) in enumerate(comp_spec):
            r = get_row(comp_tb, reference=ref_k)
            pt, lo, hi = [float(r[ck]) for ck in ["diff_G_minus_L_purity_rp", "boot10k_pur_ci_low", "boot10k_pur_ci_high"]]
            c = Y if i == 5 else A
            z1.plot([lo, hi], [5 - i] * 2, lw=1.4, c=c)
            z1.scatter(pt, 5 - i, fc=c, ec="white", marker="D" if i == 5 else "o", lw=0.6, s=32, zorder=3)
            self.rec("S3B", "comp", f"reference={ref_k}", "289 patients (10,000 boot)", "Glyco5_minus_Lipo8_PurityRP",
                     pt, f"{pt:+.3f} [{lo:+.3f},{hi:+.3f}]")
        self.t(6, 234, "Non-ISR excludes 14 stress-response genes.", 6.8, g)
        self.t(248, 241, "Nominal 95% intervals. The four-gene result does not", 6.8, g)
        self.t(248, 252, "survive adjustment across four or six comparisons.", 6.8, g)

        self.title(6, 273, "C", "Cox scores against 1,000 random gene sets")
        self.t(6, 290, "Univariable z statistics    /    bands show the central 95% of reference values    ·    q₉ within outcome", 6.95, g)
        null = self.tables["null"]
        kk = [A_COL, "mTOR_Mtx_Div", "mTOR_MacMarker_Div", M_COL, "Mac_Marker",
              "CAF_Marker", "Prolif_Core", "Mtx_Epi", "Mtx_Strict_Up54"]
        assert len(null) == 27 and np.min(vals(null, "fdr_joint9_sensitivity")) > 0.05
        gr = []
        for j, (ep, lab) in enumerate([("TCGA_OS", "TCGA OS"), ("TCGA_PFI", "TCGA PFI"), ("GSE44001_DFS", "GSE44001 DFS")]):
            x = 56 + 141 * j
            self.t(x + 53, 310, lab, 7.15, I, True, "center")
            self.t(x + 114, 310, "q₉", 6.95, g, True, "center")
            zz = self.ax(x, 319, 96, 131)
            gr.append(zz)
            zz.set(ylim=(-0.5, 8.5), xlim=(-4.3, 4.3))
            zz.set_xticks([-3, 0, 3])
            zz.set_yticks(range(8, -1, -1), ["A", "D", "H", "M", "K", "CAF", "Prolif.", "Epi31", "Up54"] if j == 0 else [""] * 9)
            zz.spines["left"].set_visible(False)
            zz.tick_params(axis="y", length=0)
            zz.axvline(0, c=sl, lw=0.7, ls=":")
            for i, k_mod in enumerate(kk):
                r = get_row(null, module=k_mod, cohort=ep)
                lo, hi, pt, p, q = [float(r[v]) for v in ["null_p025", "null_p975", "obs_z", "perm_p_mc_plus1", "fdr_joint9_sensitivity"]]
                assert -4.2 < min(lo, pt) and max(hi, pt) < 4.2
                zz.plot([lo, hi], [8 - i, 8 - i], lw=5.6, c="#D8E7EC")
                zz.scatter(pt, 8 - i, fc=M if p < 0.05 else "white", ec=M if p < 0.05 else D, s=23, lw=0.87, zorder=4)
                self.t(x + 114, 319 + 131 / 9.0 * (i + 0.5), f"{q:.3f}", 6.75, g, False, "center")
                if k_mod == "mTOR_Mtx_Div":
                    self.rec("S3C", "null", f"cohort={ep};module={k_mod}", "1,000 random gene sets", "Cox_z_vs_Null",
                             pt, f"z={pt:+.2f};q9={q:.3f}")
        self.marker(9, 475, M)
        self.t(16, 475, "Nominal P < 0.05", 6.9, M, True)
        self.t(128, 475, "No comparison passed q₉ < 0.05 across the nine scores in any outcome.", 6.95, g)
        self.finish([[z, z1], gr], pdf_pages=pdf)

    def build_all(self) -> list:
        self.fig1()
        self.fig2()
        self.fig3()
        self.fig5()
        af8_path = self.fig_dir / "Additional_file_8_Supplementary_Figures_S1_S3.pdf"
        with PdfPages(str(af8_path), metadata={"CreationDate": None}) as pdf:
            self.fig_s1(pdf)
            self.fig_s2(pdf)
            self.fig_s3(pdf)
        return self.prov_rows


def sync_submission_and_frozen_assets(proj_root: Path, fig_dir: Path, res_dir: Path, prov_rows: list) -> None:
    sub_fig = proj_root / "submission_Human_Genomics" / "Figures"
    sub_ga = proj_root / "submission_Human_Genomics" / "Graphical_Abstract"
    sub_af = proj_root / "submission_Human_Genomics" / "Additional_files"
    for d in (sub_fig, sub_ga, sub_af):
        d.mkdir(parents=True, exist_ok=True)

    ref_f4 = proj_root / "ref_data" / "frozen_p2_assets" / "Fig4.pdf"
    ref_ga = proj_root / "ref_data" / "frozen_p2_assets" / "Graphical_Abstract.svg"
    assert ref_f4.is_file() and sha256_file(ref_f4) == FROZEN_FIG4_SHA256, "Frozen ref Fig4.pdf missing or hash mismatch!"
    assert ref_ga.is_file() and sha256_file(ref_ga) == FROZEN_GA_SHA256, "Frozen ref Graphical_Abstract.svg missing or hash mismatch!"

    # Byte-exact copy of frozen P2 master assets (NEVER resaved or re-encoded)
    for dst_f4 in (fig_dir / "Fig4.pdf", sub_fig / "Fig4.pdf"):
        shutil.copyfile(ref_f4, dst_f4)
        assert sha256_file(dst_f4) == FROZEN_FIG4_SHA256
    for dst_ga in (fig_dir / "Graphical_Abstract.svg", sub_ga / "Graphical_Abstract.svg"):
        shutil.copyfile(ref_ga, dst_ga)
        assert sha256_file(dst_ga) == FROZEN_GA_SHA256

    for k in ("Fig1.pdf", "Fig2.pdf", "Fig3.pdf", "Fig5.pdf"):
        shutil.copyfile(fig_dir / k, sub_fig / k)
    shutil.copyfile(
        fig_dir / "Additional_file_8_Supplementary_Figures_S1_S3.pdf",
        sub_af / "Additional_file_8_Supplementary_Figures_S1_S3.pdf",
    )

    prov_path = res_dir / "05_panel_data_provenance_R9.tsv"
    cols = ["figure", "panel", "source_table", "filter_key", "denominator", "direction", "full_precision_value", "displayed_value"]
    with open(prov_path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(prov_rows)
    print(f"[Figures] Wrote {len(prov_rows)} panel provenance records -> {prov_path.name}", flush=True)


def verify_shuffle_invariance(res_dir: Path, base_fig_dir: Path, base_prov: list) -> None:
    print("[Figures] Running row-shuffle invariance check across all 28 input tables (seed=20260909)...", flush=True)
    shuf_tables = load_all_tables(res_dir, shuffle_seed=20260909)
    with tempfile.TemporaryDirectory(prefix="r9_fig_shuffle_") as td:
        t_fig = Path(td) / "figures"
        t_qa = t_fig / "qa"
        b2 = FigureSuiteBuilder(shuf_tables, t_fig, t_qa)
        shuf_prov = b2.build_all()
        assert shuf_prov == base_prov, "Provenance records changed after shuffling input table rows!"
        for fk in ("Fig1", "Fig2", "Fig3", "Fig5", "FigS1", "FigS2", "FigS3"):
            a1 = np.asarray(Image.open(base_fig_dir / f"{fk}.png"))
            a2 = np.asarray(Image.open(t_fig / f"{fk}.png"))
            max_diff = int(np.max(np.abs(a1.astype(np.int32) - a2.astype(np.int32))))
            assert max_diff == 0, f"Row-shuffle invariance failed on {fk}.png (max pixel diff={max_diff})"
    print("[Figures] Row-shuffle invariance PASSED: 7/7 600-dpi PNGs & all provenance records 100% invariant!", flush=True)


def main() -> int:
    ap = argparse.ArgumentParser(description="Draw compartment score figures from the analysis tables")
    ap.add_argument("results_dir", nargs="?", default=None)
    ap.add_argument("figures_dir", nargs="?", default=None)
    ap.add_argument("project_root", nargs="?", default=None)
    ap.add_argument("--verify-shuffle-invariance", action="store_true")
    args = ap.parse_args()

    auto_root = Path(__file__).resolve().parent.parent
    proj_root = Path(args.project_root) if args.project_root else Path(os.environ.get("MTOR_R10_DIR", os.environ.get("MTOR_R9_DIR", str(auto_root))))
    res_dir = Path(args.results_dir) if args.results_dir else (proj_root / "results")
    fig_dir = Path(args.figures_dir) if args.figures_dir else (proj_root / "figures")
    qa_dir = fig_dir / "qa"

    tables = load_all_tables(res_dir, shuffle_seed=None)
    builder = FigureSuiteBuilder(tables, fig_dir, qa_dir)
    prov_rows = builder.build_all()
    sync_submission_and_frozen_assets(proj_root, fig_dir, res_dir, prov_rows)

    if args.verify_shuffle_invariance:
        verify_shuffle_invariance(res_dir, fig_dir, prov_rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
