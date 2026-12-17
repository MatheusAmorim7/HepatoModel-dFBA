#!/usr/bin/env python3
"""Pre-voo T5: replica offline do campo serina com a lei cinetica J = E - P*C por host (C pos-transporte do voxel do host,
mesma grandeza que o tumor ve), tumor no teto MCF7 x C/(K+C) limitado pelo estoque. Mesma replica do T4 (validada a 1e-13),
so a troca dos hosts passa de fixa a cinetica (a replica cinetica foi validada no KT1). Tambem a banda de P do KT (sensibilidade, nao roda no motor)."""
import json, re, sys, numpy as np, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parent; NB = HERE.parent; sys.path.insert(0, str(HERE))
from replica import read_case, Transport, K, VOX
from tumor_offline import NET, KSER, GDW
LBSER = -NET["lb"][NET["ids"].index("R_EX_ser_L_e")]
META = json.load(open(HERE / "inputs/arms.json"))
def tvox(xml):
    b = re.search(r'<tumor_network [^>]*>(.*?)</tumor_network>', Path(xml).read_text(), re.S).group(1)
    return np.array([int(v) for v in re.findall(r'<voxel id="(\d+)"', b)]), np.array([float(c) for c in re.findall(r'<voxel id="\d+" cells="([^"]+)"', b)])
def kinetic(xml, nh, Pover=None):
    t = Path(xml).read_text(); kb = re.search(r'<kinetic_exchange [^>]*E_default="([^"]+)" P_default="([^"]+)">(.*?)</kinetic_exchange>', t, re.S)
    E = np.full(nh, float(kb.group(1))); P = np.full(nh, float(kb.group(2)))
    for c, e, p in re.findall(r'<host id="(\d+)" E="([^"]+)" P="([^"]+)" />', kb.group(3)): E[int(c)] = float(e); P[int(c)] = float(p)
    if Pover is not None: P[:] = Pover
    return E, P
def simulate(arm, Pover=None, start=200):
    xml = HERE / "inputs" / arm / "control.xml"; case = read_case(xml); f = case["fields"].index("serine"); dt = case["dt"]
    T = Transport(dt, case["ge"], case["gw"], case["plasma"], case["Vb"], case["node_map"])
    Cin = case["inlets"].get("serine", 0.0); q = case["init"][:, f].copy(); b = np.full(K, Cin)
    src = META[arm]["origem"].split("/"); vox = pd.read_csv(NB / src[0] / "runs" / src[1] / "hosts.csv").voxel.values
    E, P = kinetic(xml, len(vox), Pover); tv, tc = tvox(xml); Jsum = []
    for step in range(case["steps"]):
        c, b = T.advance(q / VOX, b, Cin); avail = c * VOX; nxt = avail.copy()
        J = E - P * avail[vox] / VOX
        if step >= start:
            C = avail[tv] / VOX; per = tc * GDW * dt / 60; u = per * LBSER * C / (KSER + C)
            res = np.where(avail[tv] > 0, np.minimum(1e-12, avail[tv] * .5), 0); u = np.minimum(u, np.maximum(0, avail[tv] - res)); nxt[tv] -= u
        np.add.at(nxt, vox, J * .12 * dt / 60); assert (nxt >= -1e-15).all(), "estoque negativo na replica"; q = nxt
    exp = E > 0
    return avail, dict(J_exp_media=float(J[exp].mean()), J_nexp_media=float(J[~exp].mean()), J_nexp_min=float(J[~exp].min()))
F41 = tvox(NB / "lobule_tumor_network_2026_12_10/inputs/fel_perf_r075/control.xml")[0]
ser41 = lambda a: float(1e3 * a[F41].mean() / VOX)
def decomp(v):
    p2, p4, n2, n4 = v["kin_perf2_r150"], v["kin_perf4_r150"], v["kin_pnh2_r150"], v["kin_pnh4_r150"]
    H = .5 * ((p2 - n2) + (p4 - n4)); D = .5 * ((p2 - p4) + (n2 - n4)); return dict(H=H, D=D, I=(p2 - p4) - (n2 - n4), frac_H=H / (H + D))
out = dict(previsao={}, J={}, banda_P={})
for a in META:
    av, j = simulate(a); out["previsao"][a] = ser41(av); out["J"][a] = j; print(a, f"{ser41(av):.4f}", j)
out["decomp"] = decomp(out["previsao"]); print("decomp P=0.826", out["decomp"])
for Pv in (0.552, 1.144):
    v = {a: ser41(simulate(a, Pover=Pv)[0]) for a in META}; out["banda_P"][str(Pv)] = dict(serina=v, decomp=decomp(v)); print("P", Pv, v, decomp(v))
json.dump(out, open(HERE / "PREFLIGHT_T5.json", "w"), indent=1)
