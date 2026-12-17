#!/usr/bin/env python3
"""Pontua T5-0..T5-5 (PROTOCOL_T5.md). Escreve SCORES_T5.json."""
import gzip, json, re, sys, hashlib
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; NB = HERE.parent; NBP = NB.parent
T2, T3, T4 = NB / "lobule_tumor_network_2026_12_10", NB / "lobule_tumor_t3_2026_12_11", NB / "lobule_tumor_t4_2026_12_11"
sys.path.insert(0, str(HERE)); from replica import read_case, VOX, N
META = json.load(open(HERE / "inputs/arms.json")); SEALED = json.load(open(HERE / "sealed_mtimes.json")); PRE = json.load(open(HERE / "PREFLIGHT_T5.json"))["previsao"]
F = read_case(HERE / "inputs/kin_perf2_r150/control.xml")["fields"]; NF = len(F); fo, fs = F.index("oxygen"), F.index("serine"); BLK = 3 * N * NF * 8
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
        if (d / "kinetic.csv").exists(): k = pd.read_csv(d / "kinetic.csv"); R[a]["kinetic_ultimo"] = k.iloc[-1].to_dict()
S["bracos"] = R
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
S["T5-0"] = dict(sha_t5=sha(HERE / "native_t3"), sha_t3=sha(T3 / "native_t3")); S["T5-0"]["passa"] = S["T5-0"]["sha_t5"] == S["T5-0"]["sha_t3"]
S["T5-1"] = dict(detalhe={a: R[a].get("steps", R[a]["status"]) for a in META}, passa=all(R[a]["status"] == "accepted" and R[a]["steps"] == 600 for a in META))
rel = {a: (R[a]["serina41_uM"] / PRE[a] - 1) if R[a]["status"] == "accepted" else None for a in META}
S["T5-2"] = dict(rel=rel, previsto=PRE, passa=all(v is not None and abs(v) <= 1e-6 for v in rel.values()))
v = {a: R[a].get("serina41_uM") for a in META}
if all(x is not None for x in v.values()):
    p2, p4, n2, n4 = v["kin_perf2_r150"], v["kin_perf4_r150"], v["kin_pnh2_r150"], v["kin_pnh4_r150"]
    H = .5 * ((p2 - n2) + (p4 - n4)); D = .5 * ((p2 - p4) + (n2 - n4)); I = (p2 - p4) - (n2 - n4); fH = H / (H + D)
    fT4 = json.load(open(T4 / "SCORES_T4.json"))["T4-3"]["r150"]["frac_H"]
    S["T5-3"] = dict(H=H, D=D, I=I, frac_H=fH, frac_H_T4=fT4, passa=fH >= .85 and abs(I) <= .5 and abs(fH - fT4) <= .03)
    fixed = json.load(open(T4 / "SCORES_T4.json"))["T4-3"]["r150"]["perf2"]
    S["T5-4"] = dict(fixa=fixed, cinetica=p2, razao=fixed / p2, passa=1.18 <= fixed / p2 <= 1.26)
else:
    S["T5-3"] = dict(passa=False, motivo="braco nao aceito"); S["T5-4"] = dict(passa=False, motivo="braco nao aceito")
changed = []
for k, (mt, sz) in SEALED.items():
    p = NBP / k
    if not p.exists() or p.stat().st_mtime_ns != mt or p.stat().st_size != sz: changed.append(k)
led = {a: R[a].get("ledger_max_pmol") for a in META}
S["T5-5"] = dict(ledger=led, sealed_alterados=changed, n_sealed=len(SEALED), passa=all(x is not None and x <= 1e-9 for x in led.values()) and not changed)
S["placar"] = f"{sum(S[f'T5-{i}']['passa'] for i in range(6))}/6"
json.dump(S, open(HERE / "SCORES_T5.json", "w"), indent=1, default=float)
for i in range(6): print(f"T5-{i}", "PASSA" if S[f"T5-{i}"]["passa"] else "FALHA")
print("placar", S["placar"])
