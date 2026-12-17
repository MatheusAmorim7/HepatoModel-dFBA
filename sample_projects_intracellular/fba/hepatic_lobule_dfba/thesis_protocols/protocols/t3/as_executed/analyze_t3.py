#!/usr/bin/env python3
"""Pontua T3-0..T3-8 (PROTOCOL_T3.md). Escreve SCORES_T3.json."""
import gzip, json, re, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; NB = HERE.parent; T2 = NB / "lobule_tumor_network_2026_12_10"
sys.path.insert(0, str(HERE)); from replica import read_case, VOX, N
from tumor_offline import NET, bounds_voxel, solve_l1
NR = 225; K = 48; META = json.load(open(HERE / "inputs/arms.json")); SEALED = json.load(open(HERE / "sealed_mtimes.json")); X = HERE / "inputs"
F = read_case(X / "fel_pnh_r075/control.xml")["fields"]; NF = len(F); fo, fs = F.index("oxygen"), F.index("serine"); BLK = 3 * N * NF * 8
def tvox(xml):
    t = Path(xml).read_text(); b = re.search(r'<tumor_network [^>]*>(.*?)</tumor_network>', t, re.S).group(1)
    return [int(v) for v in re.findall(r'<voxel id="(\d+)"', b)], [float(c) for c in re.findall(r'<voxel id="\d+" cells="([^"]+)"', b)]
def status(d):
    if (d / "rejection.json").exists(): return dict(status="rejected", **json.load(open(d / "rejection.json")))
    if (d / "summary.json").exists(): return dict(status="accepted", steps=json.load(open(d / "summary.json"))["accepted_steps"])
    return dict(status="not_executed")
def state_at(d, k):
    with gzip.open(d / "states.f64.gz") as f:
        f.seek(k * BLK); return np.frombuffer(f.read(BLK), "<f8").reshape(3, N, NF)[1]
F41 = tvox(T2 / "inputs/fel_perf_r075/control.xml")[0]
def summ(d, xml, k):
    tv, _ = tvox(xml); b = state_at(d, k)
    return dict(O2_media_uM=float(1e3 * b[tv, fo].mean() / VOX), O2_min_uM=float(1e3 * b[tv, fo].min() / VOX), serina41_uM=float(1e3 * b[F41, fs].mean() / VOX))
S = {}; R = {}
for a, m in META.items():
    d = HERE / "runs" / a; R[a] = status(d)
    if R[a]["status"] == "accepted" and a != "PAR_t3":
        R[a].update(summ(d, X / a / "control.xml", m["steps"] - 1)); R[a]["ledger_max_pmol"] = float(pd.read_csv(d / "ledger.csv").ledger_error_pmol.abs().max())
T2R = {a: summ(T2 / "runs" / a, T2 / "inputs" / a / "control.xml", 599) for a in ("fel_perf_r150", "fel_avas_r150", "d98_perf_r150", "d98_avas_r150", "fel_avas_r075")}
T2R["fel_avas_r075_passo400"] = summ(T2 / "runs/fel_avas_r075", T2 / "inputs/fel_avas_r075/control.xml", 399)
S["bracos"] = R; S["referencias_T2"] = T2R
# T3-0
ok = {}; d = HERE / "runs/PAR_t3"; ref = T2 / "runs/fel_perf_r075"; ntv = len(tvox(X / "PAR_t3/control.xml")[0])
for fn, blk, n in (("states.f64.gz", BLK, 220), ("fluxes.f64.gz", 3000 * NR * 8, 220), ("vessel.f64.gz", NF * K * 8, 220), ("tumor_fluxes.f64.gz", ntv * NET["n"] * 8, 20)):
    a = gzip.open(d / fn).read() if (d / "summary.json").exists() else b""; b = gzip.open(ref / fn).read(n * blk); ok[fn] = len(a) == n * blk and a == b
S["T3-0"] = dict(detalhe=ok, passa=all(ok.values()))
# T3-1
need = {a: (600 if META[a]["tipo_T3"] == "pnh" else 1600) for a in META if META[a]["tipo_T3"] in ("pnh",) or a in ("fel_avas_r075_dt005", "fel_avas_r075_ocr")}
S["T3-1"] = dict(detalhe={a: R[a].get("steps", R[a]["status"]) for a in need}, passa=all(R[a]["status"] == "accepted" and R[a]["steps"] == n for a, n in need.items()))
# T3-2
r2 = R["fel_avas_r150_ocr"]; p2 = (r2["status"] == "rejected" and r2.get("kind") == "tumor_LP_infeasible" and r2.get("commits", -1) >= 800) or (r2["status"] == "accepted" and r2["O2_min_uM"] < 5)
S["T3-2"] = dict(detalhe=r2, passa=bool(p2))
# T3-3
o, c = R["fel_avas_r075_ocr"], R["fel_avas_r075_dt005"]
if o["status"] == c["status"] == "accepted":
    dd = c["O2_media_uM"] - o["O2_media_uM"]; S["T3-3"] = dict(media=o["O2_media_uM"], minimo=o["O2_min_uM"], queda_adicional=dd, passa=40 <= o["O2_media_uM"] <= 52 and 4 <= dd <= 12 and o["O2_min_uM"] >= 30)
else: S["T3-3"] = dict(detalhe=[o, c], passa=False)
# T3-4
if c["status"] == "accepted":
    r = T2R["fel_avas_r075_passo400"]; e1 = abs(c["O2_media_uM"] / r["O2_media_uM"] - 1); e2 = abs(c["serina41_uM"] / r["serina41_uM"] - 1)
    S["T3-4"] = dict(dt005=c, dt002_passo400=r, rel_O2=e1, rel_serina=e2, passa=e1 <= .02 and e2 <= .02)
else: S["T3-4"] = dict(detalhe=c, passa=False)
# T3-5
p = R["fel_pnh_r150"]; q = R["d98_pnh_r150"]
if p["status"] == "accepted" and q["status"] == "accepted":
    f = (p["serina41_uM"] - T2R["fel_avas_r150"]["serina41_uM"]) / (T2R["fel_perf_r150"]["serina41_uM"] - T2R["fel_avas_r150"]["serina41_uM"])
    S["T3-5"] = dict(f_vaso_fel_r150=f, fel_pnh_r150=p["serina41_uM"], d98_pnh_r150=q["serina41_uM"], passa=f >= .5 and 111.1 <= q["serina41_uM"] <= 116.6)
    fr = R["fel_pnh_r075"]
    if fr["status"] == "accepted":
        S["T3-5"]["f_vaso_fel_r075_exploratorio"] = (fr["serina41_uM"] - 19.474122690327157) / (21.872739947013056 - 19.474122690327157)
else: S["T3-5"] = dict(detalhe=[p, q], passa=False)
# T3-6
pn = [a for a in META if META[a]["tipo_T3"] == "pnh"]
S["T3-6"] = dict(detalhe={a: R[a].get("O2_min_uM") for a in pn}, passa=all(R[a].get("O2_min_uM", -1) >= 55 for a in pn))
# T3-7
t7 = []; a = "fel_avas_r075_ocr"
if (HERE / "runs" / a / "tumor_fluxes.f64.gz").exists():
    tv, tc = tvox(X / a / "control.xml"); jo = NET["ids"].index("R_EX_o2_e"); b = state_at(HERE / "runs" / a, 800)
    with gzip.open(HERE / "runs" / a / "tumor_fluxes.f64.gz") as fz: tf = np.frombuffer(fz.read(len(tv) * NET["n"] * 8), "<f8").reshape(len(tv), NET["n"])
    for t in range(3):
        lo, hi = bounds_voxel({F[q]: b[tv[t], q] for q in range(NF)}, F, tc[t], 0.005); cap = -lo[jo]; hi[jo] = min(hi[jo], -min(1.17, cap))
        r = solve_l1(lo, hi); t7.append(dict(voxel=tv[t], motor=float(np.abs(tf[t]).sum()), offline=float(r.fun) if r.status == 0 else None, O2_motor=float(tf[t, jo])))
S["T3-7"] = dict(detalhe=t7, passa=len(t7) == 3 and all(x["offline"] is not None and abs(x["motor"] - x["offline"]) <= 1e-6 * abs(x["offline"]) for x in t7))
led = {a: R[a].get("ledger_max_pmol") for a in R if R[a]["status"] == "accepted" and a != "PAR_t3"}; chg = []
for f, (mt, sz) in SEALED.items():
    st = (NB.parent / f).stat()
    if st.st_mtime_ns != mt or st.st_size != sz: chg.append(f)
S["T3-8"] = dict(ledger=led, sealed_alterados=chg, passa=all(v <= 1e-9 for v in led.values()) and not chg)
keys = [f"T3-{i}" for i in range(9)]; S["placar"] = f"{sum(bool(S[k]['passa']) for k in keys)}/9"
json.dump(S, open(HERE / "SCORES_T3.json", "w"), indent=1, default=float)
for k in keys: print(k, "PASSA" if S[k]["passa"] else "FALHA")
print("placar", S["placar"])
