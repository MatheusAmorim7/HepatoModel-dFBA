#!/usr/bin/env python3
"""Pontua T4-0..T4-5 (PROTOCOL_T4.md). Escreve SCORES_T4.json."""
import gzip, json, re, sys, hashlib
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; NB = HERE.parent; NBP = NB.parent
T2, T3 = NB / "lobule_tumor_network_2026_12_10", NB / "lobule_tumor_t3_2026_12_11"
sys.path.insert(0, str(HERE)); from replica import read_case, VOX, N
META = json.load(open(HERE / "inputs/arms.json")); SEALED = json.load(open(HERE / "sealed_mtimes.json")); PRE = json.load(open(HERE / "PREFLIGHT_T4.json"))["previsao"]
F = read_case(HERE / "inputs/fel_pnh2_r075/control.xml")["fields"]; NF = len(F); fo, fs = F.index("oxygen"), F.index("serine"); BLK = 3 * N * NF * 8
def tvox(xml):
    b = re.search(r'<tumor_network [^>]*>(.*?)</tumor_network>', Path(xml).read_text(), re.S).group(1)
    return [int(v) for v in re.findall(r'<voxel id="(\d+)"', b)]
def status(d):
    if (d / "rejection.json").exists(): return dict(status="rejected", **json.load(open(d / "rejection.json")))
    if (d / "summary.json").exists(): return dict(status="accepted", steps=json.load(open(d / "summary.json"))["accepted_steps"])
    return dict(status="not_executed")
F41 = tvox(T2 / "inputs/fel_perf_r075/control.xml")
def summ(run, xml):
    n = json.load(open(run / "summary.json"))["accepted_steps"]
    with gzip.open(run / "states.f64.gz") as f: f.seek((n - 1) * BLK); b = np.frombuffer(f.read(BLK), "<f8").reshape(3, N, NF)[1]
    tv = tvox(xml)
    return dict(O2_media_uM=float(1e3 * b[tv, fo].mean() / VOX), O2_min_uM=float(1e3 * b[tv, fo].min() / VOX), serina41_uM=float(1e3 * b[F41, fs].mean() / VOX))
S = {}; R = {}
for a in META:
    d = HERE / "runs" / a; R[a] = status(d)
    if R[a]["status"] == "accepted":
        R[a].update(summ(d, HERE / "inputs" / a / "control.xml")); R[a]["ledger_max_pmol"] = float(pd.read_csv(d / "ledger.csv").ledger_error_pmol.abs().max())
REF = {"perf2_r150": summ(T2 / "runs/fel_perf_r150", T2 / "inputs/fel_perf_r150/control.xml"), "pnh4_r150": summ(T3 / "runs/fel_pnh_r150", T3 / "inputs/fel_pnh_r150/control.xml"),
       "perf2_r075": summ(T2 / "runs/fel_perf_r075", T2 / "inputs/fel_perf_r075/control.xml"), "pnh4_r075": summ(T3 / "runs/fel_pnh_r075", T3 / "inputs/fel_pnh_r075/control.xml")}
S["bracos"] = R; S["cantos_existentes"] = REF
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
S["T4-0"] = dict(sha_t4=sha(HERE / "native_t3"), sha_t3=sha(T3 / "native_t3")); S["T4-0"]["passa"] = S["T4-0"]["sha_t4"] == S["T4-0"]["sha_t3"]
S["T4-1"] = dict(detalhe={a: R[a].get("steps", R[a]["status"]) for a in META}, passa=all(R[a]["status"] == "accepted" and R[a]["steps"] == 600 for a in META))
rel = {a: (R[a]["serina41_uM"] / PRE[a] - 1) if R[a]["status"] == "accepted" else None for a in META}
S["T4-2"] = dict(rel=rel, previsto=PRE, passa=all(v is not None and abs(v) <= 1e-6 for v in rel.values()))
def decomp(r):
    p2, p4, n2, n4 = REF[f"perf2_{r}"]["serina41_uM"], R[f"fel_perf4_{r}"].get("serina41_uM"), R[f"fel_pnh2_{r}"].get("serina41_uM"), REF[f"pnh4_{r}"]["serina41_uM"]
    if p4 is None or n2 is None: return None
    H = .5 * ((p2 - n2) + (p4 - n4)); D = .5 * ((p2 - p4) + (n2 - n4)); I = (p2 - p4) - (n2 - n4)
    return dict(perf2=p2, perf4=p4, pnh2=n2, pnh4=n4, H=H, D=D, I=I, frac_H=H / (H + D))
d150, d075 = decomp("r150"), decomp("r075")
S["T4-3"] = dict(r150=d150, r075_exploratorio=d075, passa=bool(d150 and d150["frac_H"] >= .85 and abs(d150["I"]) <= .5))
o2 = {a: R[a].get("O2_min_uM") for a in META}
S["T4-4"] = dict(detalhe=o2, passa=all(o2[a] is not None and o2[a] >= (57 if "perf4" in a else 63) for a in META))
changed = []
for k, (mt, sz) in SEALED.items():
    p = NBP / k
    if not p.exists() or p.stat().st_mtime_ns != mt or p.stat().st_size != sz: changed.append(k)
led = {a: R[a].get("ledger_max_pmol") for a in META}
S["T4-5"] = dict(ledger=led, sealed_alterados=changed, n_sealed=len(SEALED), passa=all(v is not None and v <= 1e-9 for v in led.values()) and not changed)
S["placar"] = f"{sum(S[f'T4-{i}']['passa'] for i in range(6))}/6"
json.dump(S, open(HERE / "SCORES_T4.json", "w"), indent=1)
for i in range(6): print(f"T4-{i}", "PASSA" if S[f"T4-{i}"]["passa"] else "FALHA")
print("placar", S["placar"])
