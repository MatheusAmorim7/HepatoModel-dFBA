#!/usr/bin/env python3
"""Pre-voo AP com o LP de verdade (nao a formula): o orcamento de N medido por via
arteriovenosa sustenta a exportacao de serina que o tumor precisa? Escreve PREFLIGHT_AP.json."""
import json, logging, sys
from pathlib import Path
import numpy as np, cobra
from cobra.util.array import create_stoichiometric_matrix
from scipy import sparse
from scipy.optimize import linprog
logging.disable(50)
HERE = Path(__file__).resolve().parent; NB = HERE.parent
sys.path.insert(0, str(NB / "lobule_tumor_sink_nitrogen_scenarios_2026_12_07")); from scenarios import NIN, NOUT
sys.path.insert(0, str(NB / "lobule_local_induction_2026_12_08")); from scenarios4 import ring_hosts
PRJ = HERE.parents[1] / "sample_projects_intracellular/fba/hepatic_lobule_dfba"
sys.path.insert(0, str(PRJ / "scripts")); from common import reaction_ids, cells_info
RX = reaction_ids(); M = cobra.io.read_sbml_model(str(PRJ / "config/host_atpm21.6.xml"))
S = sparse.csr_matrix(create_stoichiometric_matrix(M)); n = len(RX); J = {r: i for i, r in enumerate(RX)}
SER, UR = J["EX_HC00068_s"], J["EX_HC00089_s"]
B0 = np.fromfile(NB / "lobule_tumor_serine_focus_2026_12_07/runs/T0_control/bounds.f64").reshape(3000, n, 2)
_, VOX, SEG_H, _ = cells_info(); RING = ring_hosts("N788")

UNIT = 321.0
AV = {"vdP_baixo": 154.0, "vdP_alto": 185.5, "Felig_NH3": 190.0}   # umol N/min
E_CROSS = 0.1709; E_BAND = (0.1612, 0.1818); E_MEAS = 0.016
def g_of(Nav): return (Nav / UNIT) / 0.4315
def bounds(h, g, U, s):
    b = B0[h].copy()
    for r in NIN: b[J[r], 0] *= g
    for r in NOUT: b[J[r], 1] *= g
    b[UR] = [U, U]; b[SER] = (s, s); return b
def feas(h, g, U, s):
    return linprog(np.zeros(n), A_eq=S, b_eq=np.zeros(S.shape[0]), bounds=bounds(h, g, U, s), method="highs-ds").status == 0
def smax(h, g, U):
    if not feas(h, g, U, 0.0): return None
    lo, hi = 0.0, 1.0
    for _ in range(28):
        m = (lo + hi) / 2
        if feas(h, g, U, m): lo = m
        else: hi = m
    return lo
# amostra: um host por segmento + hosts do anel de cada segmento presente
SAMPLE = sorted({int(np.where(SEG_H == s)[0][0]) for s in range(8)} | {int(RING[0]), int(RING[len(RING)//2]), int(RING[-1])})
print("amostra de hosts:", SAMPLE)
print("\n%-10s %5s | %6s | %8s %8s | %s" % ("aporte N", "U", "g", "s_max LP", "formula", "E=0,1709 cabe?"))
out = {}
for nome, Nav in AV.items():
    g = g_of(Nav)
    for U in (0.19, 0.21):
        vals = [smax(h, g, U) for h in SAMPLE]
        ok = [v for v in vals if v is not None]
        lp = float(min(ok)) if ok else None          # o gargalo e o host MAIS restrito
        an = 0.4315 * g - 2 * U
        cabe = all(feas(h, g, U, E_CROSS) for h in SAMPLE)
        cabe_anel = all(feas(h, g, U, E_CROSS) for h in SAMPLE if h in set(RING))
        out[f"{nome}|U{U}"] = dict(aporte_umol_min=Nav, g=g, U=U, smax_LP_min=lp, smax_formula=an,
            E_cross_viavel=bool(cabe), E_cross_viavel_no_anel=bool(cabe_anel), E_medido_viavel=bool(all(feas(h, g, U, E_MEAS) for h in SAMPLE)),
            margem_pct=(100 * (lp / E_CROSS - 1)) if lp else None, hosts_inviaveis_de_3000=None)
        print("%-10s %5.2f | %6.4f | %8.4f %8.4f | %s (margem %+.1f%%)" % (nome, U, g, lp if lp else float("nan"), an,
              "SIM" if cabe else "NAO", out[f"{nome}|U{U}"]["margem_pct"] or 0))
# contagem completa nos 3000 para os casos de fronteira
print("\ncontagem completa nos 3000 hospedeiros, E = 0,1709:")
for k, r in out.items():
    if r["smax_LP_min"] is None: continue
    bad = sum(not feas(h, r["g"], r["U"], E_CROSS) for h in range(3000))
    r["hosts_inviaveis_de_3000"] = int(bad)
    print("   %-18s %4d de 3000 inviaveis" % (k, bad))
json.dump(dict(casos=out, E_cross=E_CROSS, E_band=E_BAND, E_medido=E_MEAS, unidade_umol_min=UNIT, aportes=AV,
               amostra=SAMPLE, n_anel=len(RING)), open("PREFLIGHT_AP.json", "w"), indent=1, default=float)
print("\nPREFLIGHT_AP.json escrito")
