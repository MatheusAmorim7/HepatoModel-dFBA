#!/usr/bin/env python3
"""Pre-voo do protocolo KT. (1) calibra P pela fracao de extracao medida; (2) prediz o ponto fixo
de serina no foco em funcao da capacidade de exportacao E; (3) acha o E que cruza K=12,76 uM.
Usa replica.py, validada contra o motor (ver VALIDACAO_REPLICA.txt)."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import brentq
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
from scenarios9 import *
from replica import read_case, simulate, VOX as VOXVOL

BASE = HERE.parent / "lobule_urea_zonation_2026_12_08/inputs/ASS1_060/control.xml"
case = read_case(BASE)
hosts = pd.read_csv(HERE.parent / "lobule_urea_zonation_2026_12_08/runs/ASS1_060/hosts.csv")
vox = hosts.voxel.values
TV = np.unique(vox[np.array(FOCUS)])
IN_RING = np.zeros(3000, bool); IN_RING[np.array(RING)] = True

def run(P, E_ring, Cin, steps=400, tumor=True):
    c = dict(case); c["inlets"] = dict(case["inlets"]); c["inlets"]["serine"] = Cin
    c["init"] = case["init"].copy(); c["init"][:, 6] = 0.0
    if not tumor: c["tumor"] = None
    E = np.where(IN_RING, E_ring, 0.0)
    q, b, rec = simulate(c, vox, lambda C, s: E - P * C, steps=steps)
    # convencao de todos os protocolos anteriores: instantaneo POS-TRANSPORTE (bloco 1), o que o tumor ve
    Cfoc = rec["available"][TV].mean() / VOXVOL
    return dict(q=q, b=b, rec=rec, focus_uM=1e3 * Cfoc,
                extraction=float(1 - rec["out_pmol_min"][-1] / rec["in_pmol_min"][-1]) if Cin > 0 else None,
                J_sum=float(rec["J_sum"][-1]), tumor_pmol_h=float(rec["tumor_pmol"][-50:].mean() * 3000))

def fit_P(target):
    f = lambda P: run(P, 0.0, FELIG_ART_mM, steps=250, tumor=False)["extraction"] - target
    return brentq(f, 1e-4, 50.0, xtol=1e-9, rtol=1e-12)

print("== 1. calibracao de P pela extracao esplancnica medida (E=0, sem tumor, entrada 0,1288 mM)")
P = {}
for tag, tgt in [("lo", EXTRACTION_LO), ("mid", EXTRACTION), ("hi", EXTRACTION_HI)]:
    P[tag] = fit_P(tgt); chk = run(P[tag], 0.0, FELIG_ART_mM, steps=250, tumor=False)
    print("  extracao %5.1f%% -> P = %.5f unidades/(host.mM) | captacao por host %.5f u | lobulo %.1f umol/min"
          % (100 * tgt, P[tag], -chk["J_sum"] / 3000, -chk["J_sum"] * UNIT_UMOL_MIN / 3000))

print("\n== 2. ponto fixo da serina no foco, por capacidade de exportacao (P central, anel N788)")
rows = []
for Cin, dname in [(PLASMA_NORMAL, "normal"), (PLASMA_SG, "-SG")]:
    for E in (0.0, E_MEASURED[0], E_MEASURED[1], 0.05, 0.141):
        r = run(P["mid"], E, Cin)
        rows.append(dict(dieta=dname, Cin_mM=Cin, E=E, foco_uM=r["focus_uM"], cruza=r["focus_uM"] >= K_UM,
                         J_lobulo=r["J_sum"], J_por_host_anel=(E - P["mid"] * r["focus_uM"] / 1e3),
                         tumor_pmol_h=r["tumor_pmol_h"]))
        print("  %-7s E=%.3f -> foco %7.3f uM  cruza=%-5s | J lobulo %8.2f u | tumor %.4f pmol/h"
              % (dname, E, r["focus_uM"], rows[-1]["cruza"], r["J_sum"], r["tumor_pmol_h"]))

print("\n== 3. capacidade E necessaria para cruzar K = %.2f uM" % K_UM)
need = {}
for Cin, dname in [(PLASMA_NORMAL, "normal"), (PLASMA_SG, "-SG")]:
    for tag in ("lo", "mid", "hi"):
        f = lambda E: run(P[tag], E, Cin)["focus_uM"] - K_UM
        a, b_ = 0.0, 0.30
        if f(a) >= 0: need[(dname, tag)] = 0.0; print("  %-7s P_%s: ja cruza com E=0" % (dname, tag)); continue
        if f(b_) < 0: need[(dname, tag)] = None; print("  %-7s P_%s: nao cruza nem com E=0,30" % (dname, tag)); continue
        E = brentq(f, a, b_, xtol=1e-6); need[(dname, tag)] = E
        print("  %-7s P_%s: E = %.4f u/host  (%.1fx o topo medido in vitro de %.3f)"
              % (dname, tag, E, E / E_MEASURED[1], E_MEASURED[1]))

json.dump(dict(P=P, extraction=dict(lo=EXTRACTION_LO, mid=EXTRACTION, hi=EXTRACTION_HI),
               fixed_points=rows, E_needed={f"{k[0]}|{k[1]}": v for k, v in need.items()},
               K_uM=K_UM, n_ring=len(RING), base_xml=str(BASE)),
          open(HERE / "PREFLIGHT_KT.json", "w"), indent=1, default=float)
print("\nPREFLIGHT_KT.json escrito")
