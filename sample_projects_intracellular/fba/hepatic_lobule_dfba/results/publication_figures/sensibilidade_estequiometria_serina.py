#!/usr/bin/env python3
"""Passo 2: Analise de sensibilidade da estequiometria serina/glicina na biomassa tumoral (+-30%)
na rede real de 382 reacoes (mcf7_base.lp.txt), para avaliar a robustez das conclusoes do Protocolo TB
(parada sem inducao, resgate paracrino, auto-sufocamento r=70->110->150 um, imunidade PHGDH-WT e
resgate dietetico d98) frente ao uso de MCF7 como proxy metabolico de PDAC.
Grava SENSIBILIDADE_SERINA_BIOMASSA.json."""
import json
from pathlib import Path
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
NB = HERE.parent
TB_DIR = NB / "gemini_tumor_biosynthesis_validation_2026_12_29"
SCORES_TB = json.load(open(TB_DIR / "SCORES_TB.json"))

# Carrega mcf7_base.lp.txt
lines = (TB_DIR / "mcf7_base.lp.txt").read_text().splitlines()
N_T, M_T = map(int, lines[0].split())
T_IDS, LB0, UB0 = [], np.zeros(N_T), np.zeros(N_T)
for j in range(N_T):
    rid, l, u = lines[1 + j].split()
    T_IDS.append(rid); LB0[j] = float(l); UB0[j] = float(u)
nnz = int(lines[1 + N_T])
triplets = []
for k in range(nnz):
    i, j, s = lines[2 + N_T + k].split()
    triplets.append((int(i), int(j), float(s)))

tidx = lambda r: T_IDS.index(r)
J_SER, J_GLY, J_PGCD, J_BIO, J_LAC = tidx("R_EX_ser_L_e"), tidx("R_EX_gly_e"), tidx("R_PGCD"), tidx("R_biomass_reaction"), tidx("R_EX_lac_L_e")
MET_SER_C = 165  # ser_L[c] em R_biomass_reaction (-0.385852)
MET_GLY_C = 100  # gly[c] em R_biomass_reaction (-0.504294)

I_t = sp.eye(N_T, format="csc")
A_ub_t = sp.vstack([sp.hstack([I_t, -I_t]), sp.hstack([-I_t, -I_t])], format="csc")
b_eq_t = np.zeros(M_T); b_ub_t = np.zeros(2 * N_T)

# Concentracoes reais obtidas no motor native_tb (SCORES_TB.json)
C_NOIND = SCORES_TB["arms"]["tb_ko_noind_r070_sg"]["serina_foco_uM"]   # 0.0
C_R70   = SCORES_TB["arms"]["tb_ko_ass1_r070_sg"]["serina_foco_uM"]    # 14.6564
C_R110  = SCORES_TB["arms"]["tb_ko_ass1_r110_sg"]["serina_foco_uM"]    # 12.2653
C_R150  = SCORES_TB["arms"]["tb_ko_ass1_r150_sg"]["serina_foco_uM"]    # 9.2125
C_D98   = SCORES_TB["arms"]["tb_ko_d98_r150_noind"]["serina_foco_uM"]  # 75.5997

FACTORS = [0.70, 0.85, 1.00, 1.15, 1.30]
C_GRID = [0.0, 2.0, 5.0, 8.0, 9.2125, 10.5283, 12.2653, 12.8, 14.6564, 17.3843, 25.0, 40.0, 60.0, 75.5997, 98.0]

def build_S(scale_fac):
    rows, cols, vals = [], [], []
    for i, j, s in triplets:
        if j == J_BIO and i in (MET_SER_C, MET_GLY_C):
            vals.append(s * scale_fac)
        else:
            vals.append(s)
        rows.append(i); cols.append(j)
    return sp.csc_matrix((vals, (rows, cols)), shape=(M_T, N_T))

def solve_point(S_mat, c_ser_uM, ko=True):
    A_eq = sp.hstack([S_mat, sp.csc_matrix((M_T, N_T))], format="csc")
    lb, ub = LB0.copy(), UB0.copy()
    lb[J_LAC] = ub[J_LAC] = 0.193742561180696
    lb[J_GLY] = 0.0
    lb[J_BIO] = 0.0
    if ko:
        lb[J_PGCD] = ub[J_PGCD] = 0.0
    lb[J_SER] = LB0[J_SER] * (c_ser_uM / (12.8 + c_ser_uM))
    cost = np.concatenate([np.zeros(N_T), np.ones(N_T)])
    cost[J_BIO] = -2000.0
    res = opt.linprog(cost, A_ub=A_ub_t, b_ub=b_ub_t, A_eq=A_eq, b_eq=b_eq_t,
                      bounds=list(zip(lb, ub)) + [(0.0, None)] * N_T, method="highs")
    assert res.success
    v = res.x[:N_T]
    return {"mu": float(v[J_BIO]), "v_ser": float(v[J_SER]), "pgcd": float(v[J_PGCD])}

summary = {}
curves = {}
print(f"{'scale':>6s} | {'ser/bio':>8s} | {'WT_mu':>8s} | {'noInd':>7s} | {'KO_r70':>8s} (%WT) | {'KO_r110':>8s} | {'KO_r150':>8s} (%WT) | {'drop70->150':>11s} | {'d98_noInd':>9s} (%WT)")
print("-" * 108)
for fac in FACTORS:
    S_m = build_S(fac)
    wt_r150 = solve_point(S_m, C_R150, ko=False)
    ko_0    = solve_point(S_m, C_NOIND, ko=True)
    ko_70   = solve_point(S_m, C_R70, ko=True)
    ko_110  = solve_point(S_m, C_R110, ko=True)
    ko_150  = solve_point(S_m, C_R150, ko=True)
    ko_d98  = solve_point(S_m, C_D98, ko=True)
    ser_per_bio = (-ko_70["v_ser"]) / ko_70["mu"]
    drop_pct = 100.0 * (1.0 - ko_150["mu"] / ko_70["mu"])
    summary[f"{fac:.2f}"] = {
        "scale_factor": fac,
        "ser_per_bio_mmol_gDW": ser_per_bio,
        "mu_wt_r150": wt_r150["mu"],
        "pgcd_wt_r150": wt_r150["pgcd"],
        "mu_ko_noind": ko_0["mu"],
        "mu_ko_r70": ko_70["mu"],
        "pct_wt_r70": 100.0 * ko_70["mu"] / wt_r150["mu"],
        "mu_ko_r110": ko_110["mu"],
        "pct_wt_r110": 100.0 * ko_110["mu"] / wt_r150["mu"],
        "mu_ko_r150": ko_150["mu"],
        "pct_wt_r150": 100.0 * ko_150["mu"] / wt_r150["mu"],
        "self_starvation_drop_pct": drop_pct,
        "wt_over_ko_r150": wt_r150["mu"] / ko_150["mu"],
        "mu_ko_d98_noind": ko_d98["mu"],
        "pct_wt_d98_noind": 100.0 * ko_d98["mu"] / wt_r150["mu"],
    }
    curves[f"{fac:.2f}"] = {
        "C_uM": C_GRID,
        "mu_KO": [solve_point(S_m, c, ko=True)["mu"] for c in C_GRID],
        "mu_WT": [solve_point(S_m, c, ko=False)["mu"] for c in C_GRID],
    }
    s = summary[f"{fac:.2f}"]
    print(f"{fac:6.2f} | {ser_per_bio:8.5f} | {s['mu_wt_r150']:8.5f} | {s['mu_ko_noind']:7.4f} | {s['mu_ko_r70']:8.5f} ({s['pct_wt_r70']:4.1f}%) | {s['mu_ko_r110']:8.5f} | {s['mu_ko_r150']:8.5f} ({s['pct_wt_r150']:4.1f}%) | {drop_pct:10.2f}% | {s['mu_ko_d98_noind']:9.5f} ({s['pct_wt_d98_noind']:4.1f}%)")

out = {"factors": FACTORS, "summary": summary, "curves": curves}
(HERE / "SENSIBILIDADE_SERINA_BIOMASSA.json").write_text(json.dumps(out, indent=1))
print("\nwrote SENSIBILIDADE_SERINA_BIOMASSA.json")
