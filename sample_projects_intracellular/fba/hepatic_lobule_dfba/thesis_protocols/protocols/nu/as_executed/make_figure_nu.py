#!/usr/bin/env python3
"""Figura do protocolo NU.
A: serina de tecido por par (g,U), com o limiar e a extensao medida da inducao.
B: hepatocitos necessarios para cruzar o limiar, por par, contra a extensao medida."""
import json, sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); from scenarios5 import PAIRS, K_UM
S = json.load(open(HERE / "SCORES_NU.json")); IL = json.load(open(HERE.parent / "lobule_local_induction_2026_12_08/SCORES_IL.json"))
MEAS_HOSTS = 754   # extensao medida da inducao: 244 um (literature_ganguly_induction_extent)
fig, ax = plt.subplots(1, 2, figsize=(11.8, 4.5))
# --- A: por par, no anel N788
pairs = [("A3", 4.350, "#8a8a8a"), ("vdP", S["vdP_N788"]["focus_tissue_serine_uM"], "#2a6fb0"),
         ("vdPhi", S["vdPhi_N788"]["focus_tissue_serine_uM"], "#7a4fa0"), ("felig", S["felig_N788"]["focus_tissue_serine_uM"], "#c0702a")]
x = np.arange(len(pairs))
ax[0].axhspan(0, K_UM, color="#f2c0b4", alpha=0.30, lw=0)
ax[0].axhline(K_UM, color="#b03a2a", lw=1.3, ls="--")
ax[0].text(3.45, K_UM + 0.7, "limiar, 13 µM", fontsize=8.6, color="#b03a2a", ha="right")
ax[0].bar(x, [p[1] for p in pairs], 0.56, color=[p[2] for p in pairs])
for i, (k, v, _) in enumerate(pairs):
    ax[0].text(i, v + 0.5, "%.1f" % v, ha="center", fontsize=9, color="#333")
    ax[0].text(i, -2.4, "g=%.1f\nU=%.2f" % (PAIRS[k]["g"], PAIRS[k]["U"]), ha="center", fontsize=7.6, color="#666")
ax[0].set_xticks(x); ax[0].set_xticklabels(["A3\n(herdado)", "van de Poll", "van de Poll\n(topo)", "Felig"], fontsize=8.6)
ax[0].set_ylim(0, 23); ax[0].set_ylabel("serina no tecido do foco (µM)")
ax[0].set_title("A. Mesma geometria (788 hepatócitos), pares de N diferentes", fontsize=10, loc="left")
ax[0].tick_params(axis="x", pad=24)
# --- B: hepatocitos necessarios
hb = S["hosts_needed_by_pair"]; order = ["A3", "vdP", "vdPhi", "felig"]
y = np.arange(len(order))
for i, k in enumerate(order):
    lo, hi = hb[k]
    ax[1].barh(i, hi - lo, left=lo, height=0.5, color=["#8a8a8a", "#2a6fb0", "#7a4fa0", "#c0702a"][i])
    ax[1].text(hi + 60, i, "%.0f–%.0f" % (lo, hi), va="center", fontsize=8.4, color="#444")
ax[1].axvline(MEAS_HOSTS, color="#2e7d4f", lw=1.6)
ax[1].text(MEAS_HOSTS + 70, -0.45, "extensão medida da indução: %d" % MEAS_HOSTS, fontsize=8.4, color="#2e7d4f", ha="left", va="center")
ax[1].set_yticks(y); ax[1].set_yticklabels(["A3 (herdado)", "van de Poll", "van de Poll (topo)", "Felig"], fontsize=8.8)
ax[1].set_xlim(0, 2700); ax[1].set_ylim(-0.6, 3.7); ax[1].invert_yaxis()
ax[1].set_xlabel("hepatócitos induzidos necessários para cruzar 13 µM")
ax[1].set_title("B. O aporte de N decide, não a geometria", fontsize=10, loc="left")
for a_ in ax: a_.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(HERE / "FIG_par_n_ureia.png", dpi=150); print("ok")
