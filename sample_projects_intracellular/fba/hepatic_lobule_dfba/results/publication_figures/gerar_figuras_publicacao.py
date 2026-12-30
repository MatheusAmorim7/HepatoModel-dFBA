#!/usr/bin/env python3
"""Gera as 4 figuras multi-painel de qualidade de publicacao (300 dpi PNG + SVG vetorial)
diretamente a partir dos arquivos reais SCORES_{AQD,NR,PZ,TB}.json, SENSIBILIDADE_SERINA_BIOMASSA.json
e dos campos espaciais 2D reais (states.f64.gz) de PZ."""
import gzip, json, os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_cache_pub")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

HERE = Path(__file__).resolve().parent
NB = HERE.parent
AQD_DIR = NB / "gemini_aq_disse_portal_o2_2026_12_29"
NR_DIR  = NB / "gemini_nitrogen_recycling_saturation_2026_12_29"
PZ_DIR  = NB / "gemini_paracrine_zonal_niche_2026_12_29"
TB_DIR  = NB / "gemini_tumor_biosynthesis_validation_2026_12_29"

S_AQD = json.load(open(AQD_DIR / "SCORES_AQD.json"))
S_NR  = json.load(open(NR_DIR / "SCORES_NR.json"))
S_PZ  = json.load(open(PZ_DIR / "SCORES_PZ.json"))
M_PZ  = json.load(open(PZ_DIR / "inputs/arms.json"))
S_TB  = json.load(open(TB_DIR / "SCORES_TB.json"))
S_SEN = json.load(open(HERE / "SENSIBILIDADE_SERINA_BIOMASSA.json"))

# Estilo tipografico editorial (PLoS Comput Biol / npj Syst Biol)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "svg.fonttype": "none",
})

# Paleta Okabe-Ito colorblind-safe
C_BLUE   = "#0072B2"
C_ORANGE = "#E69F00"
C_VERM   = "#D55E00"
C_TEAL   = "#009E73"
C_PURP   = "#CC79A7"
C_SKY    = "#56B4E9"
C_GRAY   = "#5A5A5A"
C_LGRAY  = "#B8B8B8"

def panel_label(ax, letter, x=-0.14, y=1.08):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=13, fontweight="bold", va="top", ha="left")

def save_fig(fig, stem):
    fig.savefig(HERE / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(HERE / f"{stem}.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {stem}.png and {stem}.svg")

# =============================================================================
# FIGURA 1: Espaco de Disse (phi = 0.049) sem contorno de gw + O2 Portal-Arterial (AQD)
# =============================================================================
def make_fig1():
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.4), gridspec_kw={"wspace": 0.34})

    # Painel A: Voxels drenados de O2 (Legado AQ Lie+LBP vs Monolitico AQD) + anotacao da deriva
    ax = axes[0]
    labels = ["AQ\nLie+LBP\nφ=1.0", "AQ\nLie+LBP\nφ=0.50", "AQ\nLie+LBP\nφ=0.20",
              "AQD\nMono\nφ=1.0", "AQD\nMono\nφ=0.049"]
    drained = [298, 972, 1884,
               S_AQD["bracos"]["aqd100_perf2"]["o2_monolithic"]["o2_drained_voxels_total"],
               S_AQD["bracos"]["aqd049_perf2"]["o2_monolithic"]["o2_drained_voxels_total"]]
    colors = [C_LGRAY, C_ORANGE, C_VERM, C_SKY, C_TEAL]
    x = np.arange(len(labels))
    bars = ax.bar(x, drained, color=colors, edgecolor="#222222", linewidth=0.7, width=0.58)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylabel("O₂-drained voxels per step (of 1,884)")
    ax.set_title("Monolithic O₂ eliminates gw bypass")
    ax.set_ylim(0, 2180)
    ax.grid(axis="y", linestyle=":", alpha=0.35)
    for b, v in zip(bars, drained):
        ax.text(b.get_x() + b.get_width()/2, v + 42, f"{v}", ha="center", va="bottom",
                fontsize=8.5, fontweight="bold", color=(C_TEAL if v == 0 else "#222222"))
    o2_drift_pct = 100.0 * (S_AQD["bracos"]["aqd049_perf2"]["O2_foco_next_uM"] / S_AQD["bracos"]["aqd100_perf2"]["O2_foco_next_uM"] - 1.0)
    ax.text(0.98, 0.56, f"O₂ drift (φ=1→0.049):\nLie+LBP: +8.4%\nMono: +{o2_drift_pct:.3f}%\n(220× smaller)",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.5,
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#F4FAF8", edgecolor=C_TEAL, linewidth=0.9))
    panel_label(ax, "A")

    # Painel B: Banda fisiologica portal-arterial PP -> PC pO2 (mmHg)
    ax = axes[1]
    b_a19 = S_AQD["bracos"]["aqd049_perf2"]
    b_89  = S_AQD["bracos"]["aqd049_dual089_perf2"]
    b_83  = S_AQD["bracos"]["aqd049_dual083_perf2"]
    b_75  = S_AQD["bracos"]["aqd049_dual075_perf2"]
    xs_pos = np.array([0.0, 1.0])
    ax.axhspan(30.0, 36.0, color=C_TEAL, alpha=0.14, label="Physiological PC pO₂ (30–36 mmHg)")
    ax.fill_between(xs_pos, [b_75["PO2_PP_mmHg"], b_75["PO2_PC_mmHg"]],
                    [b_89["PO2_PP_mmHg"], b_89["PO2_PC_mmHg"]],
                    color=C_BLUE, alpha=0.22, label="Dual band (S_in ∈ [0.750, 0.889])")
    ax.plot(xs_pos, [b_a19["PO2_PP_mmHg"], b_a19["PO2_PC_mmHg"]], "o--", color=C_GRAY, lw=1.8, ms=6,
            label=f"A19 arterial (0.95): PC={b_a19['PO2_PC_mmHg']:.1f}")
    ax.plot(xs_pos, [b_83["PO2_PP_mmHg"], b_83["PO2_PC_mmHg"]], "s-", color=C_BLUE, lw=2.3, ms=6.5,
            label=f"Dual central (0.828): PC={b_83['PO2_PC_mmHg']:.1f}")
    ax.plot(xs_pos, [b_75["PO2_PP_mmHg"], b_75["PO2_PC_mmHg"]], "v:", color=C_VERM, lw=1.5, ms=5.5,
            label=f"Dual lower (0.750): PC={b_75['PO2_PC_mmHg']:.1f}")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Periportal\n(Seg. 0)", "Pericentral\n(Seg. 7)"])
    ax.set_xlim(-0.18, 1.22)
    ax.set_ylim(10, 72)
    ax.set_ylabel("Sinusoidal blood pO₂ (mmHg)")
    ax.set_title("Dual portal–arterial O₂ (φ = 0.049)")
    ax.grid(axis="y", linestyle=":", alpha=0.35)
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.95, fontsize=7.2)
    panel_label(ax, "B")

    # Painel C: Invariancia da serina do foco e do efeito H2 em phi=0.049 e S_in=[0.75..0.95]
    ax = axes[2]
    cats = ["φ=1.0\nA19\nperf2", "φ=0.049\nA19\nperf2", "φ=0.049\nS=0.828\nperf2", "φ=0.049\nS=0.750\nperf2", "φ=0.049\nA19\npnh2"]
    vals = [
        S_AQD["bracos"]["aqd100_perf2"]["serina41_avail_uM"],
        S_AQD["bracos"]["aqd049_perf2"]["serina41_avail_uM"],
        S_AQD["bracos"]["aqd049_dual083_perf2"]["serina41_avail_uM"],
        S_AQD["bracos"]["aqd049_dual075_perf2"]["serina41_avail_uM"],
        S_AQD["bracos"]["aqd049_pnh2"]["serina41_avail_uM"],
    ]
    cols = [C_SKY, C_BLUE, C_BLUE, C_BLUE, C_VERM]
    x = np.arange(len(cats))
    bars = ax.bar(x, vals, color=cols, edgecolor="#222222", linewidth=0.7, width=0.58)
    ax.axhline(12.8, color="#222222", linestyle="--", linewidth=1.2, label="Tumor K = 12.8 µM")
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=7.6)
    ax.set_ylabel("Focus serine (F41 mean, µM)")
    ax.set_title("Focus serine & H₂ invariant (< 5 ppm)")
    ax.set_ylim(0, 23.8)
    ax.grid(axis="y", linestyle=":", alpha=0.35)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width()/2, v + 0.35, f"{v:.2f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    h2 = vals[1] - vals[4]
    ax.annotate(f"Host loss H₂\n= −{h2:.2f} µM", xy=(4, vals[4] + 1.5), xytext=(3.35, 20.6),
                ha="center", fontsize=8.0, fontweight="bold", color=C_VERM,
                arrowprops=dict(arrowstyle="->", color=C_VERM, lw=1.2))
    ax.legend(loc="upper left", frameon=True, facecolor="white", fontsize=8.0)
    panel_label(ax, "C")

    save_fig(fig, "fig1_espaco_disse_o2")

# =============================================================================
# FIGURA 2: Reciclagem Entero-Hepatica e Saturacao Endogena sob Zonacao da Ureia (NR)
# =============================================================================
def make_fig2():
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.5), gridspec_kw={"wspace": 0.34})
    arms = S_NR["arms"]
    preds = S_NR["predictions"]

    # Painel A: Cancelamento exato da reciclagem entero-hepatica (r=0% vs r=30%)
    ax = axes[0]
    uni_v = [1.0, 1.0, 1.0, 1.0]
    rec_v = [
        arms["nr_fel_rec30_perf2"]["urea_delta_pmol_last"] / arms["nr_fel_uni_perf2"]["urea_delta_pmol_last"],
        abs(arms["nr_fel_rec30_perf2"]["nh3_delta_pmol_last"]) / abs(arms["nr_fel_uni_perf2"]["nh3_delta_pmol_last"]),
        arms["nr_fel_rec30_perf2"]["serina41_uM"] / arms["nr_fel_uni_perf2"]["serina41_uM"],
        abs(arms["nr_fel_rec30_perf2"]["o2_delta_pmol_last"]) / abs(arms["nr_fel_uni_perf2"]["o2_delta_pmol_last"]),
    ]
    metrics = ["Gross\nurea", "Total\nNH₃", "Focus\nserine", "Total\nO₂"]
    x = np.arange(len(metrics))
    w = 0.34
    ax.bar(x - w/2, uni_v, width=w, color=C_LGRAY, edgecolor="#222222", lw=0.7, label="r = 0% (no recycling)")
    bars_r = ax.bar(x + w/2, rec_v, width=w, color=[C_ORANGE, C_SKY, C_TEAL, C_PURP], edgecolor="#222222", lw=0.7, label="r = 30% (Walser upper)")
    ax.axhline(1.0, color="#333333", lw=0.8, ls=":")
    for b, rv in zip(bars_r, rec_v):
        ax.text(b.get_x() + b.get_width()/2, rv + 0.05, f"{rv:.3f}×", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(metrics, fontsize=8.3)
    ax.set_ylabel("Flux / concentration relative to r = 0%")
    ax.set_title("Enterohepatic recycling cancellation")
    ax.set_ylim(0, 2.95)
    ax.grid(axis="y", ls=":", alpha=0.35)
    ax.text(0.98, 0.96, f"Serine Δ = 6.7×10⁻¹⁶\nO₂ cost = {preds['NR2']['o2_mol_per_recycled_urea']:.3f} mol O₂\nper mol recycled urea",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.4,
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#FBF5FA", edgecolor=C_PURP, lw=0.9))
    ax.legend(loc="upper left", frameon=True, facecolor="white", fontsize=7.4)
    panel_label(ax, "A")

    # Painel B: Inversao de regime sob zonacao humana da ureia (FEL N=190, U=0.21)
    ax = axes[1]
    order = [
        ("T5\nctrl",      arms["nr_ctrl_t5"]["serina41_uM"],         C_LGRAY),
        ("ASS1\nperf2",   arms["nr_fel_ass1_perf2"]["serina41_uM"],  C_TEAL),
        ("UNI\nperf2",    arms["nr_fel_uni_perf2"]["serina41_uM"],   C_BLUE),
        ("VDP\n185.5",    arms["nr_vdp_uni_perf2"]["serina41_uM"],   C_SKY),
        ("CPS1\nperf2",   arms["nr_fel_cps1_perf2"]["serina41_uM"],  C_ORANGE),
        ("ASS1\npnh2",    arms["nr_fel_ass1_pnh2"]["serina41_uM"],   C_VERM),
        ("NAGS\nperf2",   0.0,                                       "#AA2222"),
    ]
    x = np.arange(len(order))
    bars = ax.bar(x, [o[1] for o in order], color=[o[2] for o in order], edgecolor="#222222", lw=0.7, width=0.60)
    ax.axhline(12.8, color="#111111", ls="--", lw=1.3, label="Tumor K = 12.8 µM")
    ax.set_xticks(x)
    ax.set_xticklabels([o[0] for o in order], fontsize=7.6)
    ax.set_ylabel("Focus serine (F41 mean, µM)")
    ax.set_title("Human urea zonation flips K regime")
    ax.set_ylim(0, 21.5)
    ax.grid(axis="y", ls=":", alpha=0.35)
    for idx_b, (b, (_, v, _)) in enumerate(zip(bars, order)):
        if idx_b == len(order) - 1:
            ax.text(b.get_x() + b.get_width()/2, 0.8, "REJECTED\nrc=42\nvox 822", ha="center", va="bottom",
                    fontsize=7.0, fontweight="bold", color="#AA2222",
                    bbox=dict(boxstyle="round,pad=0.2", facecolor="#FDECEC", edgecolor="#AA2222", lw=0.8))
        elif 11.5 < v < 12.75:
            ax.text(b.get_x() + b.get_width()/2, v - 0.55, f"{v:.2f}", ha="center", va="top", fontsize=7.6, fontweight="bold", color="#111111")
        else:
            ax.text(b.get_x() + b.get_width()/2, v + 0.38, f"{v:.2f}", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    ax.legend(loc="upper right", frameon=True, facecolor="white", fontsize=8.0)
    panel_label(ax, "B")

    # Painel C: Fracao de hepatocitos induzidos saturados pelo teto de N (passo 599)
    ax = axes[2]
    sat_items = [
        ("T5 ctrl",       arms["nr_ctrl_t5"]["serine_realized_last"]),
        ("ASS1 (perf2)",  arms["nr_fel_ass1_perf2"]["serine_realized_last"]),
        ("ASS1 (pnh2)",   arms["nr_fel_ass1_pnh2"]["serine_realized_last"]),
        ("UNI (perf2)",   arms["nr_fel_uni_perf2"]["serine_realized_last"]),
        ("REC30 (perf2)", arms["nr_fel_rec30_perf2"]["serine_realized_last"]),
        ("VDP (perf2)",   arms["nr_vdp_uni_perf2"]["serine_realized_last"]),
        ("CPS1 (perf2)",  arms["nr_fel_cps1_perf2"]["serine_realized_last"]),
    ]
    y = np.arange(len(sat_items))
    pcts = [100.0 * s["n_ring_saturated"] / s["n_ring_active"] for _, s in sat_items]
    col_s = [C_LGRAY, C_TEAL, C_VERM, C_BLUE, C_PURP, C_SKY, C_ORANGE]
    bars = ax.barh(y, pcts, color=col_s, edgecolor="#222222", lw=0.7, height=0.62)
    ax.set_yticks(y)
    ax.set_yticklabels([k for k, _ in sat_items], fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlabel("N-saturated induced hepatocytes (%)")
    ax.set_title("Endogenous LP saturation in ring")
    ax.set_xlim(0, 142)
    ax.grid(axis="x", ls=":", alpha=0.35)
    for b, (_, s), p in zip(bars, sat_items, pcts):
        ax.text(p + 2.2, b.get_y() + b.get_height()/2, f"{s['n_ring_saturated']}/{s['n_ring_active']} ({p:.0f}%)",
                va="center", ha="left", fontsize=7.6, fontweight="bold")
    panel_label(ax, "C")

    save_fig(fig, "fig2_reciclagem_zonacao_ureia")

# =============================================================================
# FIGURA 3: Mapas 2D Reais do Nicho Espacial Co-Movel PP/MZ/PC x ASS1/CPS1 (PZ)
# =============================================================================
def read_last_serine_2d(arm_name):
    p = PZ_DIR / "runs" / arm_name / "states.f64.gz"
    step_bytes = 3 * 2500 * 25 * 8
    last = None
    with gzip.open(p, "rb") as f:
        for _ in range(600):
            last = f.read(step_bytes)
    arr = np.frombuffer(last, dtype=np.float64).reshape(3, 2500, 25)
    vaq = 0.008 * 0.049
    # Bloco 1 = available, campo 6 = serine, reshape (ny=50, nx=50)
    return (1e3 * arr[1, :, 6] / vaq).reshape(50, 50)

def make_fig3():
    fig, axes = plt.subplots(1, 4, figsize=(15.4, 4.1), gridspec_kw={"width_ratios": [1, 1, 1, 1.25], "wspace": 0.28})
    maps_cfg = [
        ("A", "pz_ass1_pp", "ASS1 — Periportal (PP)\n10.21 µM (< K)"),
        ("B", "pz_ass1_pc", "ASS1 — Pericentral (PC)\n14.66 µM (> K, unique niche)"),
        ("C", "pz_cps1_pc", "CPS1 — Pericentral (PC)\n10.53 µM (< K, collapsed)"),
    ]
    xs_grid = np.linspace(-490, 490, 50)
    ys_grid = np.linspace(-490, 490, 50)
    XX, YY = np.meshgrid(xs_grid, ys_grid)
    im = None
    for idx_m, (let, arm, title) in enumerate(maps_cfg):
        ax = axes[idx_m]
        Z = read_last_serine_2d(arm)
        cx, cy = M_PZ[arm]["center"]
        im = ax.imshow(Z, origin="lower", extent=[-500, 500, -500, 500], cmap="viridis", vmin=0.0, vmax=18.5, aspect="equal")
        # Isocontorno K = 12.8 uM
        if Z.max() >= 12.8:
            ax.contour(XX, YY, Z, levels=[12.8], colors=["white"], linestyles=["--"], linewidths=[1.4])
        # Contorno do lobulo (R=500 um), halo co-movel (r=244 um) e foco (r=70 um)
        ax.add_patch(patches.Circle((0, 0), 500, fill=False, ec="#CCCCCC", lw=0.9, ls="-"))
        ax.add_patch(patches.Circle((cx, cy), 244, fill=False, ec="#FFCC00", lw=1.2, ls=":"))
        ax.add_patch(patches.Circle((cx, cy), 70, fill=False, ec="#FF55AA", lw=1.7, ls="-"))
        ax.set_xlim(-505, 505); ax.set_ylim(-505, 505)
        ax.set_xticks([-400, 0, 400]); ax.set_yticks([-400, 0, 400])
        ax.set_xlabel("x (µm)")
        if idx_m == 0:
            ax.set_ylabel("y (µm)")
        else:
            ax.set_yticklabels([])
        ax.set_title(title, fontsize=9.3)
        ax.spines["top"].set_visible(True); ax.spines["right"].set_visible(True)
        panel_label(ax, let, x=-0.10, y=1.10)

    # Colorbar compartilhada abaixo dos paineis A-C
    cbar = fig.colorbar(im, ax=axes[:3], orientation="horizontal", fraction=0.055, pad=0.19, aspect=42)
    cbar.set_label("Extracellular serine (µM) — dashed white: K = 12.8 µM | magenta: 70 µm focus | yellow: 244 µm co-moving halo", fontsize=8.3)

    # Painel D: Interacao Zonal x Enzimatica (barras agrupadas PP, MZ, PC)
    ax = axes[3]
    a_pz = S_PZ["arms"]
    p_pz = S_PZ["predictions"]
    # Plotando PP vs PC para UNI, ASS1, CPS1 (+ MZ para UNI)
    groups = ["UNI\n(uniform)", "ASS1\n(human PP)", "CPS1\n(human PC)"]
    pp_v = [a_pz["pz_uni_pp"]["serina_foco_uM"], a_pz["pz_ass1_pp"]["serina_foco_uM"], a_pz["pz_cps1_pp"]["serina_foco_uM"]]
    pc_v = [a_pz["pz_uni_pc"]["serina_foco_uM"], a_pz["pz_ass1_pc"]["serina_foco_uM"], a_pz["pz_cps1_pc"]["serina_foco_uM"]]
    mz_uni = a_pz["pz_uni_mz"]["serina_foco_uM"]
    x = np.arange(len(groups))
    w = 0.28
    b_pp = ax.bar(x - w/2, pp_v, width=w, color=C_SKY, edgecolor="#222222", lw=0.7, label="Periportal (PP)")
    b_pc = ax.bar(x + w/2, pc_v, width=w, color=C_VERM, edgecolor="#222222", lw=0.7, label="Pericentral (PC)")
    ax.plot([0.0], [mz_uni], "D", color=C_BLUE, ms=7, mec="black", mew=0.7, zorder=5, label=f"UNI Mid-zonal ({mz_uni:.2f})")
    ax.axhline(12.8, color="#111111", ls="--", lw=1.3, label="Tumor K = 12.8 µM")
    for b, v in list(zip(b_pp, pp_v)) + list(zip(b_pc, pc_v)):
        if 12.0 < v < 12.8:
            ax.text(b.get_x() + b.get_width()/2, v - 0.55, f"{v:.2f}", ha="center", va="top", fontsize=7.5, fontweight="bold", color="white")
        else:
            ax.text(b.get_x() + b.get_width()/2, v + 0.30, f"{v:.2f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.text(1.0, 16.4, f"R_ASS1 = {p_pz['PZ3']['R_ASS1']:.2f}×", ha="center", fontsize=8.0, fontweight="bold", color=C_TEAL)
    ax.text(2.0, 13.4, f"R_CPS1 = {p_pz['PZ4']['R_CPS1']:.2f}×\n(inverted)", ha="center", fontsize=7.7, fontweight="bold", color=C_VERM)
    ax.text(0.03, 0.97, f"Pure interaction:\nR_ASS1 / R_CPS1\n= {p_pz['PZ5']['R_ASS1_over_R_CPS1']:.3f} (+44.9%)",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.5,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#FFF8EB", edgecolor=C_ORANGE, lw=0.9))
    ax.set_xticks(x)
    ax.set_xticklabels(groups, fontsize=8.2)
    ax.set_ylabel("Focus serine (40-voxel mean, µM)")
    ax.set_title("Co-moving niche × human zonation")
    ax.set_ylim(0, 21.8)
    ax.grid(axis="y", ls=":", alpha=0.35)
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.2)
    panel_label(ax, "D", x=-0.16, y=1.10)

    save_fig(fig, "fig3_nicho_espacial_comovel")

# =============================================================================
# FIGURA 4: Biossintese PHGDH-KO vs WT, Auto-Sufocamento, Sensibilidade +-30% e Grimes 2014 (TB)
# =============================================================================
def make_fig4():
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.3), gridspec_kw={"wspace": 0.35})
    a_tb = S_TB["arms"]
    p_tb = S_TB["predictions"]

    # Painel A: Curva mu(C_ser) PHGDH-WT vs PHGDH-KO com banda de sensibilidade +-30% na estequiometria + pontos do motor 600 passos
    ax = axes[0]
    cg = np.array(S_SEN["curves"]["1.00"]["C_uM"])
    mu_wt = np.array(S_SEN["curves"]["1.00"]["mu_WT"])
    mu_ko_100 = np.array(S_SEN["curves"]["1.00"]["mu_KO"])
    mu_ko_070 = np.array(S_SEN["curves"]["0.70"]["mu_KO"])
    mu_ko_130 = np.array(S_SEN["curves"]["1.30"]["mu_KO"])

    ax.plot(cg, mu_wt, "-", color=C_BLUE, lw=2.2, label="PHGDH-WT (de novo PGCD)")
    ax.fill_between(cg, mu_ko_130, mu_ko_070, color=C_VERM, alpha=0.18, label="PHGDH-KO (±30% Ser/bio band)")
    ax.plot(cg, mu_ko_100, "-", color=C_VERM, lw=2.2, label="PHGDH-KO (baseline MCF7)")
    # Sobrepoe pontos reais dos bracos 600 passos do motor native_tb
    pts_ko = [
        ("noInd", a_tb["tb_ko_noind_r070_sg"]),
        ("r150",  a_tb["tb_ko_ass1_r150_sg"]),
        ("r110",  a_tb["tb_ko_ass1_r110_sg"]),
        ("r70",   a_tb["tb_ko_ass1_r070_sg"]),
        ("d98",   a_tb["tb_ko_d98_r150_noind"]),
    ]
    for lbl, d in pts_ko:
        ax.plot(d["serina_foco_uM"], d["tumor_growth_last"]["mu_mean"], "o", color="white", mec=C_VERM, mew=1.6, ms=6.2, zorder=6)
    ax.plot(a_tb["tb_wt_ass1_r150_sg"]["serina_foco_uM"], a_tb["tb_wt_ass1_r150_sg"]["tumor_growth_last"]["mu_mean"],
            "s", color="white", mec=C_BLUE, mew=1.6, ms=6.2, zorder=6)
    ax.annotate("r=70 µm\n(56.7%)", xy=(14.66, 0.01518), xytext=(24, 0.0132), fontsize=7.5, color=C_VERM, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.9))
    ax.annotate("r=150 µm\n(44.4%)", xy=(9.21, 0.01190), xytext=(20, 0.0068), fontsize=7.5, color=C_VERM, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.9))
    ax.annotate("d98 noInd\n(90.8%)", xy=(75.60, 0.02433), xytext=(60, 0.0175), fontsize=7.5, color=C_VERM, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.9))
    ax.set_xlabel("Extracellular serine in focus (µM)")
    ax.set_ylabel("Emergent growth rate μ (h⁻¹)")
    ax.set_title("Isogenic PHGDH-WT vs KO (±30% band)")
    ax.set_xlim(-2, 102); ax.set_ylim(-0.001, 0.0315)
    ax.grid(True, ls=":", alpha=0.35)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.3)
    panel_label(ax, "A", x=-0.17, y=1.08)

    # Painel B: Barras de invasao estagiada e controles de resgate (% da taxa de WT)
    ax = axes[1]
    mu_wt_ref = a_tb["tb_wt_ass1_r150_sg"]["tumor_growth_last"]["mu_mean"]
    b_items = [
        ("KO −SG\nnoInd\n(r=70)",    100*a_tb["tb_ko_noind_r070_sg"]["tumor_growth_last"]["mu_mean"]/mu_wt_ref,  C_LGRAY),
        ("KO −SG\nASS1\n(r=70)",     100*a_tb["tb_ko_ass1_r070_sg"]["tumor_growth_last"]["mu_mean"]/mu_wt_ref,   C_TEAL),
        ("KO −SG\nASS1\n(r=110)",    100*a_tb["tb_ko_ass1_r110_sg"]["tumor_growth_last"]["mu_mean"]/mu_wt_ref,   C_ORANGE),
        ("KO −SG\nASS1\n(r=150)",    100*a_tb["tb_ko_ass1_r150_sg"]["tumor_growth_last"]["mu_mean"]/mu_wt_ref,   C_VERM),
        ("KO d98\nnoInd\n(r=150)",   100*a_tb["tb_ko_d98_r150_noind"]["tumor_growth_last"]["mu_mean"]/mu_wt_ref, C_PURP),
        ("WT −SG\nASS1\n(r=150)",    100*a_tb["tb_wt_ass1_r150_sg"]["tumor_growth_last"]["mu_mean"]/mu_wt_ref,   C_BLUE),
    ]
    x = np.arange(len(b_items))
    bars = ax.bar(x, [i[1] for i in b_items], color=[i[2] for i in b_items], edgecolor="#222222", lw=0.7, width=0.62)
    for b, (_, v, _) in zip(bars, b_items):
        ax.text(b.get_x() + b.get_width()/2, v + 1.8, f"{v:.1f}%", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    ax.annotate("", xy=(3.0, 68), xytext=(1.0, 68), arrowprops=dict(arrowstyle="->", color=C_VERM, lw=1.6))
    ax.text(1.65, 71.0, "Self-starvation: −21.6%\n(invariant across ±30% Ser/bio)", ha="center", va="bottom",
            fontsize=7.2, fontweight="bold", color=C_VERM)
    ax.set_xticks(x)
    ax.set_xticklabels([i[0] for i in b_items], fontsize=7.2)
    ax.set_ylabel("Emergent growth rate (% of PHGDH-WT)")
    ax.set_title("Staged invasion & rescue controls")
    ax.set_ylim(0, 118)
    ax.grid(axis="y", ls=":", alpha=0.35)
    panel_label(ax, "B")

    # Painel C: Confronto externo nao-circular Grimes 2014 (OCR a_37C e colapso do lactato em free_lac)
    ax = axes[2]
    tg_fix = a_tb["tb_wt_ass1_r150_sg"]["tumor_growth_last"]
    tg_fl  = a_tb["tb_wt_freelac_r150_sg"]["tumor_growth_last"]
    a_fix  = abs(tg_fix["o2_uptake_mean"]) * 0.1 / 3600.0 * 0.02545 * 1e7  # em 10^-7 m^3/kg/s
    a_fl   = p_tb["TB5"]["a_grimes_m3_kg_s_37C"] * 1e7
    a_grim = 7.29
    a_gsd  = 1.40

    labels_c = ["Model\n(fixed Lac\nWarburg)", "Model\n(free Lac\nL1)", "Grimes 2014\nDLD1 spheroid\n(measured)"]
    vals_c = [a_fix, a_fl, a_grim]
    errs_c = [0.0, 0.0, a_gsd]
    cols_c = [C_SKY, C_BLUE, C_GRAY]
    x = np.arange(len(labels_c))
    bars = ax.bar(x, vals_c, yerr=errs_c, capsize=5, color=cols_c, edgecolor="#222222", lw=0.7, width=0.56,
                  error_kw=dict(ecolor="#222222", lw=1.3))
    ax.axhspan(a_grim - a_gsd, a_grim + a_gsd, color=C_GRAY, alpha=0.14)
    for b, v, e in zip(bars, vals_c, errs_c):
        ax.text(b.get_x() + b.get_width()/2, v + e + 0.25, f"{v:.2f}", ha="center", va="bottom", fontsize=8.3, fontweight="bold")
    ax.text(0.03, 0.96, f"Free-lactate L1 outcome:\nLac: 0.194 → {tg_fl['lac_export_mean']:.3f}\nGlc: −0.188 → {tg_fl['glc_uptake_mean']:.3f}\nOCR: {p_tb['TB5']['pct_of_grimes_7_29e_7']:.1f}% of Grimes\n(honest L1 structural gap)",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.5,
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#F4F6FA", edgecolor=C_BLUE, lw=0.9))
    ax.set_xticks(x)
    ax.set_xticklabels(labels_c, fontsize=7.8)
    ax.set_ylabel("Volumetric O₂ rate a (10⁻⁷ m³ kg⁻¹ s⁻¹)")
    ax.set_title("Held-out check vs Grimes et al. 2014")
    ax.set_ylim(0, 10.6)
    ax.grid(axis="y", ls=":", alpha=0.35)
    panel_label(ax, "C")

    save_fig(fig, "fig4_biossintese_autosufocamento_tb")

if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("ALL 4 PUBLICATION FIGURES GENERATED (PNG 300 dpi + SVG)")
