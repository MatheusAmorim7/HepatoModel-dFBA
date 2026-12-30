#!/usr/bin/env python3
"""Pre-voo por braco do protocolo KT -> PREFLIGHT_ARMS.json. Numeros REGISTRADOS como previsao."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
from scenarios9 import *
from replica import read_case, simulate, VOX as VV
ZU = HERE.parent / "lobule_urea_zonation_2026_12_08"
case = read_case(ZU / "inputs/ASS1_060/control.xml")
vox = pd.read_csv(ZU / "runs/ASS1_060/hosts.csv").voxel.values
TV = np.unique(vox[np.array(FOCUS)]); R = np.zeros(3000, bool); R[np.array(RING)] = True
SAT = len(FOCUS) * TUMOR["qmax_pmol_h_per_cell"]
out = {}
for name, v in ARMS.items():
    c = dict(case); c["inlets"] = dict(case["inlets"]); c["inlets"]["serine"] = v["Cin"]
    c["init"] = case["init"].copy(); c["init"][:, 6] = 0.0
    E = np.where(R, v["E"], 0.0)
    q, b, rec = simulate(c, vox, lambda C, s: E - v["P"] * C)
    av = rec["available"]; C = av[vox] / VV; J = E - v["P"] * C
    seg = np.array([-J[SEG_H == s].mean() for s in range(8)])
    out[name] = dict(v, foco_uM=float(1e3 * av[TV].mean() / VV), tumor_pmol_h=float(rec["tumor_pmol"][-50:].mean() * 3000),
        J_lobulo=float(J.sum()), J_anel_medio=float(J[R].mean()) if v["E"] else None,
        J_anel_min=float(J[R].min()) if v["E"] else None, J_anel_max=float(J[R].max()) if v["E"] else None,
        captacao_por_segmento=[float(x) for x in seg], razao_seg0_seg7=float(seg[0] / seg[7]) if seg[7] != 0 else None,
        monotona=bool(np.all(np.diff(seg) < 0)) if abs(seg).max() > 0 else None,
        s_max_host=0.4315 * v["g"] - 2 * v["urea"])
    out[name]["cruza_K"] = out[name]["foco_uM"] >= K_UM
    out[name]["fracao_demanda"] = out[name]["tumor_pmol_h"] / SAT
json.dump(dict(arms=out, K_uM=K_UM, SAT_pmol_h=SAT, n_ring=len(RING), P_band=P_FIT_BAND), open(HERE / "PREFLIGHT_ARMS.json", "w"), indent=1)
print("%-7s %-7s %6s | %8s %6s | %8s %8s | %s" % ("braco", "Cin", "E", "foco uM", "cruza", "tumor%", "J lobulo", "J anel (min..max)"))
for k, r in out.items():
    print("%-7s %-7.4f %6.4f | %8.3f %6s | %7.1f%% %8.2f | %s" % (k, r["Cin"], r["E"], r["foco_uM"], r["cruza_K"],
        100 * r["fracao_demanda"], r["J_lobulo"], "-" if not r["E"] else "%.5f..%.5f (med %.5f)" % (r["J_anel_min"], r["J_anel_max"], r["J_anel_medio"])))
print("\ncaptacao por segmento, N_E0 (0=periportal):", " ".join("%.5f" % x for x in out["N_E0"]["captacao_por_segmento"]))
print("razao seg0/seg7 = %.4f  monotona decrescente = %s" % (out["N_E0"]["razao_seg0_seg7"], out["N_E0"]["monotona"]))
