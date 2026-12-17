#!/usr/bin/env python3
"""Pontua T2-0..T2-8 (PROTOCOL_T2.md). Escreve SCORES_T2.json."""
import gzip, json, re, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; NB = HERE.parent; RH = NB / "lobule_hb_rerun_ds_il_nu_2026_12_09"
sys.path.insert(0, str(HERE)); from replica import read_case, VOX, N
from tumor_offline import NET, MAP, bounds_voxel, solve_l1
NR = 225; K = 48; META = json.load(open(HERE / "inputs/arms.json")); SEALED = json.load(open(HERE / "sealed_mtimes.json"))
def stream(path, block):
    with gzip.open(path) as f:
        while True:
            b = f.read(block)
            if not b: return
            yield np.frombuffer(b, "<f8")
def tvox(xml):
    t = Path(xml).read_text(); blk = re.search(r'<tumor_network [^>]*>(.*?)</tumor_network>', t, re.S)
    return [int(v) for v in re.findall(r'<voxel id="(\d+)"', blk.group(1))], [float(c) for c in re.findall(r'<voxel id="\d+" cells="([^"]+)"', blk.group(1))]
def status(d):
    if (d / "rejection.json").exists(): return dict(status="rejected", **json.load(open(d / "rejection.json")))
    if (d / "summary.json").exists(): return dict(status="accepted", steps=json.load(open(d / "summary.json"))["accepted_steps"])
    return dict(status="not_executed")
def last_state(d, NF, n):
    b = None
    for k, x in enumerate(stream(d / "states.f64.gz", 3 * N * NF * 8)):
        if k == n - 1: b = x
    return b.reshape(3, N, NF)
X = HERE / "inputs"; c0 = read_case(X / "fel_glc_ctrl/control.xml"); F = c0["fields"]; NF = len(F); fo, fs, fg = F.index("oxygen"), F.index("serine"), F.index("glucose")
F41 = tvox(X / "fel_perf_r075/control.xml")[0]
S = {}
# T2-0
ok = {}
for fn, blk in (("states.f64.gz", 3 * N * NF * 8), ("fluxes.f64.gz", 3000 * NR * 8), ("vessel.f64.gz", NF * K * 8)):
    d = HERE / "runs/PAR20_t2"; a = gzip.open(d / fn).read() if (d / "summary.json").exists() else b""; b = gzip.open(RH / "runs/felig_N788_hb" / fn).read(20 * blk)
    ok[fn] = len(a) == 20 * blk and a == b
S["T2-0"] = dict(detalhe=ok, passa=all(ok.values()))
# T2-1
d = HERE / "runs/fel_glc_ctrl"; ref = RH / "runs/felig_N788_hb"; cmp = {}
if status(d)["status"] == "accepted":
    for fn, blk, shape in (("fluxes.f64.gz", 3000 * NR * 8, (3000, NR)), ("states.f64.gz", 3 * N * NF * 8, (3, N, NF)), ("vessel.f64.gz", NF * K * 8, (NF, K))):
        mx, n = 0.0, 0
        for a, b in zip(stream(d / fn, blk), stream(ref / fn, blk)):
            a = a.reshape(shape); b = b.reshape(shape); n += 1; dd = np.abs(a - b) / np.maximum(1, np.abs(b))
            if fn == "states.f64.gz": dd = np.delete(dd, fg, axis=2)
            if fn == "vessel.f64.gz": dd = np.delete(dd, fg, axis=0)
            mx = max(mx, float(dd.max()))
        cmp[fn] = dict(passos=n, max_rel=mx)
    sc = last_state(d, NF, 400)[1]; sr = last_state(ref, NF, 400)[1]
    cmp["glicose_foco_mM"] = [float(sc[F41, fg].mean() / VOX), float(sr[F41, fg].mean() / VOX)]
    S["T2-1"] = dict(detalhe=cmp, passa=all(v["passos"] == 400 and v["max_rel"] <= 1e-9 for k, v in cmp.items() if k.endswith(".gz")) and cmp["glicose_foco_mM"][0] > cmp["glicose_foco_mM"][1])
else: S["T2-1"] = dict(detalhe=status(d), passa=False)
ctrl_last = last_state(d, NF, 400)[1] if status(d)["status"] == "accepted" else None
# por braco tumoral
R = {}; ARMS = [a for a, m in META.items() if m["tipo"] == "tumor_network"]
for a in ARMS:
    d = HERE / "runs" / a; st = status(d); R[a] = st
    if st["status"] != "accepted": continue
    tv, tc = tvox(X / a / "control.xml"); last = last_state(d, NF, 600)[1]
    R[a].update(O2_foco_media_uM=float(1e3 * last[tv, fo].mean() / VOX), O2_foco_min_uM=float(1e3 * last[tv, fo].min() / VOX),
                serina_foco41_uM=float(1e3 * last[F41, fs].mean() / VOX), glicose_foco_mM=float(last[tv, fg].mean() / VOX),
                ledger_max_pmol=float(pd.read_csv(d / "ledger.csv").ledger_error_pmol.abs().max()))
    if ctrl_last is not None: R[a]["queda_O2_vs_ctrl_uM"] = float(1e3 * (ctrl_last[tv, fo].mean() - last[tv, fo].mean()) / VOX)
    tl = pd.read_csv(d / "tumor_network.csv", header=0, names=["step", "voxels", "obj"] + F + ["ser_min"]); R[a]["tumor_ultimo_passo_pmol"] = {f: float(tl[f].iloc[-1]) for f in ("oxygen", "glucose", "lactate", "serine", "glutamine")}
S["bracos"] = R
S["T2-2"] = dict(detalhe={a: R[a]["status"] for a in ARMS}, passa=all(R[a]["status"] == "accepted" and R[a].get("steps") == 600 for a in ARMS))
# T2-3 e T2-7: reconstrucao offline a partir do bloco available
def offline(a, step, nvox=None, binding=False):
    d = HERE / "runs" / a; tv, tc = tvox(X / a / "control.xml"); n = NET["n"]; jser = NET["ids"].index("R_EX_ser_L_e"); out = []
    sts = stream(d / "states.f64.gz", 3 * N * NF * 8); tfs = stream(d / "tumor_fluxes.f64.gz", len(tv) * n * 8)
    for k, x in enumerate(sts):
        if k < 200: continue
        tf = next(tfs).reshape(len(tv), n)
        if step is not None and k != step: continue
        av = x.reshape(3, N, NF)[1]
        for t in range(len(tv) if nvox is None else nvox):
            lo, hi = bounds_voxel({F[q]: av[tv[t], q] for q in range(NF)}, F, tc[t], 0.02)
            if binding: out.append(abs(tf[t, jser] - lo[jser]) <= 1e-9)
            else: r = solve_l1(lo, hi); out.append(dict(voxel=tv[t], motor=float(np.abs(tf[t]).sum()), offline=float(r.fun) if r.status == 0 else None))
        if step is not None: break
    return out
t3 = {}
for a in ("fel_perf_r075", "fel_avas_r150"):
    if R[a]["status"] == "accepted": t3[a] = offline(a, 200, nvox=3)
S["T2-3"] = dict(detalhe=t3, passa=len(t3) == 2 and all(r["offline"] is not None and abs(r["motor"] - r["offline"]) <= 1e-6 * abs(r["offline"]) for v in t3.values() for r in v))
S["T2-4"] = dict(detalhe={a: R[a].get("queda_O2_vs_ctrl_uM") for a in ("fel_perf_r075", "fel_perf_r150")},
                 passa=all(R[a].get("queda_O2_vs_ctrl_uM") is not None and R[a]["queda_O2_vs_ctrl_uM"] <= 5 for a in ("fel_perf_r075", "fel_perf_r150")))
a5, b5 = R["fel_avas_r075"], R["fel_avas_r150"]
S["T2-5"] = dict(detalhe=dict(avas_r075_media=a5.get("O2_foco_media_uM"), avas_r150_min=b5.get("O2_foco_min_uM")),
                 passa=a5.get("O2_foco_media_uM", -1) >= 40 and 5 <= b5.get("O2_foco_min_uM", -1) <= 35)
s6 = dict(fel_perf=R["fel_perf_r075"].get("serina_foco41_uM"), d98_perf=R["d98_perf_r075"].get("serina_foco41_uM"), fel_avas=R["fel_avas_r075"].get("serina_foco41_uM"))
S["T2-6"] = dict(detalhe=s6, referencias=dict(fel_RH=20.667311097426094, d98_RH=114.46798141061869),
                 passa=None not in s6.values() and s6["fel_perf"] > 20.667311097426094 and s6["d98_perf"] > 114.46798141061869 and s6["fel_avas"] < s6["fel_perf"])
b7 = {}
for a in ("fel_perf_r075", "d98_perf_r075"):
    if R[a]["status"] == "accepted": x = offline(a, None, binding=True); b7[a] = float(np.mean(x))
S["T2-7"] = dict(fracao_no_teto=b7, passa=b7.get("fel_perf_r075", 0) >= 0.95 and b7.get("d98_perf_r075", 1) <= 0.05)
led = {a: R[a].get("ledger_max_pmol") for a in ARMS}; chg = {}
for f, (mt, sz) in SEALED.items():
    p = NB.parent / f; s_ = p.stat()
    if s_.st_mtime_ns != mt or s_.st_size != sz: chg[f] = 1
S["T2-8"] = dict(ledger=led, sealed_alterados=chg, passa=all(v is not None and v <= 1e-9 for v in led.values()) and not chg)
keys = [f"T2-{i}" for i in range(9)]; S["placar"] = f"{sum(bool(S[k]['passa']) for k in keys)}/9"
json.dump(S, open(HERE / "SCORES_T2.json", "w"), indent=1, default=float)
for k in keys: print(k, "PASSA" if S[k]["passa"] else "FALHA")
print("placar", S["placar"])
