#!/usr/bin/env python3
"""Pontua HB0-HB7 (PROTOCOL_HB.md). Referencias: corridas originais de AP, KT e NH. Escreve SCORES_HB.json."""
import gzip, json, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; NB = HERE.parent
PRJ = HERE.parents[1] / "sample_projects_intracellular/fba/hepatic_lobule_dfba"
sys.path.insert(0, str(PRJ / "scripts")); from common import reaction_ids, cells_info
sys.path.insert(0, str(HERE)); from replica import read_case, VOX, N
RX = reaction_ids(); NR = len(RX); _, VOXH, SEG_H, SEG_V = cells_info(); VOXH = np.asarray(VOXH); SEG_V = np.asarray(SEG_V)
AP, KT, NH = NB / "lobule_assumption_propagation_2026_12_08", NB / "lobule_serine_kinetic_exchange_2026_12_08", NB / "lobule_nitrogen_high_urea_2026_12_08"
META = json.load(open(HERE / "inputs/arms.json")); K, SEG = 48, 8; O2C = RX.index("EX_HC00017_s")
ORIG = {"FEL_U021": AP, "VDP_U021": AP, "S_Ex": KT, **{a: NH for a in ["U045_on", "U060_on", "U060_off", "U080_on", "U100_on", "U100_off"]}}
def po2(S, p50=26.8, nh=2.7): S = min(max(S, 1e-3), .999); return p50 * (S / (1 - S)) ** (1 / nh)

def last(path, block, n):
    f = gzip.open(path)
    for _ in range(n): b = f.read(block)
    return b

def metrics(d, xml):
    if (d / "rejection.json").exists():
        r = json.load(open(d / "rejection.json")); out = dict(status="rejected", kind=r["kind"], voxel=r["failed_voxel"], commits=r["commits"])
        c = read_case(xml); NF = len(c["fields"]); av = np.fromfile(d / "rejected_available.f64").reshape(N, NF); occ = np.unique(VOXH)
        for f in ("oxygen", "ammonia", "glycerol"):
            j = c["fields"].index(f); med = np.median(av[occ, j]); out[f"{f}_voxel_falha_sobre_mediana"] = float(av[r["failed_voxel"], j] / med)
        return out
    if not (d / "summary.json").exists(): return dict(status="not_executed")
    c = read_case(xml); NF = len(c["fields"]); n = json.load(open(d / "summary.json"))["accepted_steps"]
    st = np.frombuffer(last(d / "states.f64.gz", 3 * N * NF * 8, n), "<f8").reshape(3, N, NF)
    fl = np.frombuffer(last(d / "fluxes.f64.gz", 3000 * NR * 8, n), "<f8").reshape(3000, NR)
    ves = np.frombuffer(last(d / "vessel.f64.gz", NF * K * 8, n), "<f8").reshape(NF, K)
    av = st[1]; fs, fo = c["fields"].index("serine"), c["fields"].index("oxygen"); TV = np.array(sorted(c["tumor"]["voxels"])); occ = np.unique(VOXH)
    cin = c["inlets"]["oxygen"]; rel = [float(ves[fo, s::SEG].mean() / cin) for s in range(SEG)]; o2t = av[:, fo] / VOX
    return dict(status="accepted", steps=n, foco_serina_uM=float(1e3 * av[TV, fs].mean() / VOX), consumo_O2=float(-fl[:, O2C].sum()),
                extracao_vaso=1 - rel[-1], conteudo_rel_seg=rel, PO2_PP_PC=[po2(rel[0] * .95), po2(rel[-1] * .95)],
                O2_tecido_PC_PP=float(o2t[occ][SEG_V[occ] == 7].mean() / o2t[occ][SEG_V[occ] == 0].mean()),
                ledger_max_pmol=float(pd.read_csv(d / "ledger.csv").ledger_error_pmol.abs().max()))

R = {}
for a, m in META.items():
    if a.startswith("PAR"): continue
    R[a] = metrics(HERE / "runs" / a, HERE / "inputs" / a / "control.xml")
    R[a + "|original"] = metrics(ORIG[m["rotulo"]] / "runs" / m["rotulo"], ORIG[m["rotulo"]] / "inputs" / m["rotulo"] / "control.xml") if a.endswith("_hb") else None
S = {"resultados": R}

# HB0 paridade byte a byte nos 20 passos
def prefix_equal(run, ref, NF):
    ok = {}
    for fn, blk in (("states.f64.gz", 3 * N * NF * 8), ("fluxes.f64.gz", 3000 * NR * 8), ("vessel.f64.gz", NF * K * 8)):
        a = gzip.open(run / fn).read(); b = gzip.open(ref / fn).read(20 * blk); ok[fn] = (len(a) == 20 * blk) and a == b
    return ok
par = {}
for p, ref in (("PAR20_hb_default", AP / "runs/FEL_U021"), ("PAR20_hb_equal", AP / "runs/FEL_U021"), ("PAR20NH_hb_default", NH / "runs/U045_on")):
    d = HERE / "runs" / p; NF = len(read_case(HERE / "inputs" / p / "control.xml")["fields"])
    par[p] = prefix_equal(d, ref, NF) if (d / "summary.json").exists() else dict(status="not_completed")
S["HB0"] = dict(detalhe=par, passa=all(all(v is True for v in x.values()) for x in par.values()))
v = R["VDP_U021_hb"]; S["HB1"] = dict(detalhe=v, passa=v["status"] == "rejected" and v["voxel"] == 626 and v["commits"] == 0)
h2 = {}
for a in ("FEL_U021_hb", "S_Ex_hb", "U045_on_hb", "U060_off_hb"):
    x, o = R[a], R[a + "|original"]
    h2[a] = dict(status=x["status"], serina=x.get("foco_serina_uM"), original=o.get("foco_serina_uM"),
                 desvio_rel=((abs(x["foco_serina_uM"] / o["foco_serina_uM"] - 1) if o["foco_serina_uM"] != 0 else abs(x["foco_serina_uM"] - o["foco_serina_uM"])) if x["status"] == "accepted" else None))
S["HB2"] = dict(detalhe=h2, passa=all(r["status"] == "accepted" and r["desvio_rel"] <= 1e-9 for r in h2.values()))
x = R["FEL_U021_hb"]; o = R["FEL_U021_hb|original"]
S["HB3"] = dict(extracao=x.get("extracao_vaso"), extracao_original=o["extracao_vaso"], PO2_PP_PC=x.get("PO2_PP_PC"), PO2_original=o["PO2_PP_PC"],
                O2_tecido_PC_PP=x.get("O2_tecido_PC_PP"), O2_tecido_PC_PP_original=o["O2_tecido_PC_PP"],
                passa=x["status"] == "accepted" and abs(x["extracao_vaso"] - 0.151) <= 0.010 and 43 <= x["PO2_PP_PC"][1] <= 48)
S["HB4"] = dict(variacao_rel=(x["consumo_O2"] / o["consumo_O2"] - 1) if x["status"] == "accepted" else None,
                passa=x["status"] == "accepted" and abs(x["consumo_O2"] / o["consumo_O2"] - 1) <= 0.01)
orig_step = dict(U060_on=349, U080_on=81, U100_on=53, U100_off=57); h5 = {}
for a, s0 in orig_step.items():
    r = R[a + "_hb"]; h5[a] = dict(status=r["status"], passo=r.get("commits"), passo_original=s0, voxel=r.get("voxel"),
                                   razoes=dict((k, r[k]) for k in r if k.endswith("mediana")))
S["HB5"] = dict(detalhe=h5, passa=all(r["status"] == "rejected" and r["passo"] >= r["passo_original"] for r in h5.values()))
band = {a: R[a]["status"] for a in ("U060_on_hb036", "U060_on_hb", "U060_on_hb0485")}
S["HB6"] = dict(detalhe=band, passa=len(set(band.values())) == 1)
led = {a: r["ledger_max_pmol"] for a, r in R.items() if r and r.get("status") == "accepted" and "|" not in a}
S["HB7"] = dict(detalhe=led, passa=bool(led) and max(led.values()) <= 1e-9)
keys = [f"HB{i}" for i in range(8)]; S["placar"] = f"{sum(S[k]['passa'] for k in keys)}/8"
json.dump(S, open(HERE / "SCORES_HB.json", "w"), indent=1, default=float)
for k in keys: print(k, "PASSA" if S[k]["passa"] else "FALHA")
print("placar", S["placar"])
