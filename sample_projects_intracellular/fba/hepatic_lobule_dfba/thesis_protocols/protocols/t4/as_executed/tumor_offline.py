#!/usr/bin/env python3
"""Replica offline (scipy/highs) da LP tumoral do native_t2: mesmo arquivo mcf7_base.lp.txt, mesmos limites por voxel.
Uso como modulo: from tumor_offline import NET, MAP, solve_voxel."""
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from pathlib import Path
HERE = Path(__file__).resolve().parent
def load(path=HERE / "mcf7_base.lp.txt"):
    L = path.read_text().split("\n"); n, m = map(int, L[0].split()); ids, lb, ub = [], [], []
    for k in range(n): a, b, c = L[1 + k].split(); ids.append(a); lb.append(float(b)); ub.append(float(c))
    nnz = int(L[1 + n]); I, J, V = [], [], []
    for k in range(nnz): i, j, s = L[2 + n + k].split(); I.append(int(i)); J.append(int(j)); V.append(float(s))
    return dict(n=n, m=m, ids=ids, lb=np.array(lb), ub=np.array(ub), S=sp.csr_matrix((V, (I, J)), shape=(m, n)))
NET = load()
MAP = {"R_EX_o2_e": "oxygen", "R_EX_glc_e": "glucose", "R_EX_lac_L_e": "lactate", "R_EX_ser_L_e": "serine", "R_EX_gln_L_e": "glutamine",
       "R_EX_glu_L_e": "glutamate", "R_EX_nh4_e": "ammonia", "R_EX_ala_L_e": "alanine", "R_EX_asp_L_e": "aspartate", "R_EX_asn_L_e": "asparagine",
       "R_EX_tyr_L_e": "tyrosine", "R_EX_phe_L_e": "phenylalanine", "R_EX_gly_e": "glycine", "R_EX_arg_L_e": "arginine", "R_EX_orn_e": "ornithine",
       "R_EX_urea_e": "urea", "R_EX_co2_e": "CO2"}
LAC_FIX = 0.193742561180696; KSER = 0.0128; GDW = 0.2
def bounds_voxel(avail_pmol, fields, cells, dt):
    """avail_pmol: dict campo -> pmol no tecido do voxel (bloco 'available'). Mesma regra do motor (reserva, MM da serina, lactato fixo)."""
    lo, hi = NET["lb"].copy(), NET["ub"].copy(); per = cells * GDW * dt / 60
    for rid, f in MAP.items():
        j = NET["ids"].index(rid); av = avail_pmol[f]; reserve = min(1e-12, av * .5) if av > 0 else 0; cap = max(0., av - reserve) / per
        l = lo[j]
        if rid == "R_EX_ser_L_e": C = av / .008; l = l * C / (KSER + C)
        lo[j] = max(l, -cap)
    j = NET["ids"].index("R_EX_lac_L_e"); lo[j] = hi[j] = LAC_FIX
    return lo, hi
def solve_l1(lo, hi):
    n = NET["n"]; S = NET["S"]; I = sp.identity(n)
    A_ub = sp.vstack([sp.hstack([I, -I]), sp.hstack([-I, -I])]); A_eq = sp.hstack([S, sp.csr_matrix((NET["m"], n))])
    r = linprog(np.r_[np.zeros(n), np.ones(n)], A_ub=A_ub, b_ub=np.zeros(2 * n), A_eq=A_eq, b_eq=np.zeros(NET["m"]),
                bounds=list(zip(lo, hi)) + [(0, None)] * n, method="highs")
    return r
