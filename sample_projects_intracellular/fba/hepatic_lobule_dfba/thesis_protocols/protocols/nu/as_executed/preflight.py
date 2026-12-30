#!/usr/bin/env python3
"""Preflight estatico do protocolo NU: para cada par (g, U), confirma que o hepatocito
sustenta o teto s_max = 0.4315g - 2U com os limites de N escalados por g, e localiza o
s_max real por bisseccao. Escreve PREFLIGHT.json. Nenhuma simulacao nova."""
import json, logging, sys
from pathlib import Path
import numpy as np, cobra
from cobra.util.array import create_stoichiometric_matrix
from scipy import sparse
from scipy.optimize import linprog
logging.disable(50)
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); from scenarios5 import *
PRJ = HERE.parents[1] / "sample_projects_intracellular/fba/hepatic_lobule_dfba"
sys.path.insert(0, str(PRJ / "scripts")); from common import reaction_ids
RX = reaction_ids(); M = cobra.io.read_sbml_model(str(PRJ / "config/host_atpm21.6.xml"))
S = sparse.csr_matrix(create_stoichiometric_matrix(M)); n = len(RX); J = {r: i for i, r in enumerate(RX)}
SER, UREA = J["EX_HC00068_s"], J["EX_HC00089_s"]
B0 = np.fromfile(HERE.parents[1] / "notebooks/lobule_tumor_serine_focus_2026_12_07/runs/T0_control/bounds.f64").reshape(3000, n, 2)
def bounds(h, g, U, s):
    b = B0[h].copy()
    for r in NIN: b[J[r], 0] *= g          # captacao: limite inferior (negativo) escalado
    for r in NOUT: b[J[r], 1] *= g         # liberacao: limite superior escalado
    b[UREA] = [U, U]; b[SER] = (s, s); return b
def feas(h, g, U, s):
    return linprog(np.zeros(n), A_eq=S, b_eq=np.zeros(S.shape[0]), bounds=bounds(h, g, U, s), method="highs-ds").status == 0
def smax_real(h, g, U):
    lo, hi = 0.0, 1.0
    if not feas(h, g, U, 0.0): return None
    for _ in range(26):
        m = (lo + hi) / 2
        if feas(h, g, U, m): lo = m
        else: hi = m
    return lo
SAMPLE = [0, 500, 1200, 1884, 2500, 2999]
out = dict(pairs={}, arms={}, K_uM=K_UM, plasma_serine_mM=PLASMA_SERINE_mM,
           coefficient_uM_per_unit_host=0.110, coefficient_src="IL N788, medido")
for pk, pv in PAIRS.items():
    r = dict(pv); r["s_max_analytic"] = pv["s_max"]
    if pk != "tracer":
        vals = [smax_real(h, pv["g"], pv["U"]) for h in SAMPLE]
        r["s_max_LP_sample"] = vals
        r["s_max_LP_min"] = min(v for v in vals if v is not None)
        r["feasible_at_analytic_all_3000"] = int(sum(not feas(h, pv["g"], pv["U"], pv["s_max"]) for h in range(3000)))
    out["pairs"][pk] = r
for ak, av in ARMS.items():
    tot = len(av["hosts"]) * av["task"]
    out["arms"][ak] = dict(pair=av["pair"], ring=av["ring"], n_hosts=len(av["hosts"]), task=av["task"],
        total_unit_hosts=tot, predicted_tissue_uM=tot * 0.110, predicted_crosses_K=bool(tot * 0.110 >= K_UM))
print(json.dumps(out, indent=1)); (HERE / "PREFLIGHT.json").write_text(json.dumps(out, indent=1))
