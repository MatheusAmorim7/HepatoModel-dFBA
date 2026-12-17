#!/usr/bin/env python3
"""Pontua PF-0..PF-5 (PROTOCOL_PF.md). Escreve SCORES_PF.json. Nada e reparado: rejeicao e resultado."""
import gzip, hashlib, json, re, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; NB = HERE.parent; NBP = NB.parent
T3, T5 = NB / "lobule_tumor_t3_2026_12_11", NB / "lobule_tumor_t5_2026_12_11"
sys.path.insert(0, str(HERE)); from replica import read_case, VOX, N
META = {k: v for k, v in json.load(open(HERE / "inputs/arms.json")).items() if not k.startswith("_")}
SEALED = json.load(open(HERE / "sealed_mtimes.json")); PRE = json.load(open(HERE / "PREFLIGHT_PF.json"))["previsao"]
F = read_case(HERE / "inputs/pf_pc_r075/control.xml")["fields"]; NF = len(F); fo, fs = F.index("oxygen"), F.index("serine"); BLK = 3 * N * NF * 8
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def tvox(xml):
    b = re.search(r'<tumor_network [^>]*>(.*?)</tumor_network>', Path(xml).read_text(), re.S).group(1)
    return [int(v) for v in re.findall(r'<voxel id="(\d+)"', b)]


def status(d):
    if (d / "rejection.json").exists(): return dict(status="rejected", **json.load(open(d / "rejection.json")))
    if (d / "summary.json").exists(): return dict(status="accepted", steps=json.load(open(d / "summary.json"))["accepted_steps"])
    return dict(status="not_executed")


def summ(run, xml):
    n = json.load(open(run / "summary.json"))["accepted_steps"]
    with gzip.open(run / "states.f64.gz") as f:
        f.seek((n - 1) * BLK); b = np.frombuffer(f.read(BLK), "<f8").reshape(3, N, NF)[1]
    tv = tvox(xml)
    return dict(serina_foco_uM=float(1e3 * b[tv, fs].mean() / VOX), serina_foco_min_uM=float(1e3 * b[tv, fs].min() / VOX),
                O2_foco_media_uM=float(1e3 * b[tv, fo].mean() / VOX), O2_foco_min_uM=float(1e3 * b[tv, fo].min() / VOX), voxels_foco=len(tv))


S, R = {}, {}
for a in META:
    d = HERE / "runs" / a; R[a] = status(d)
    if R[a]["status"] == "accepted":
        R[a].update(summ(d, HERE / "inputs" / a / "control.xml"))
        R[a]["ledger_max_pmol"] = float(pd.read_csv(d / "ledger.csv").ledger_error_pmol.abs().max())
        if (d / "kinetic.csv").exists(): R[a]["kinetic_ultimo"] = pd.read_csv(d / "kinetic.csv").iloc[-1].to_dict()
S["bracos"] = R
ok = lambda a: R[a]["status"] == "accepted"

S["PF-0"] = dict(sha_pf=sha(HERE / "native_t3"), sha_t3=sha(T3 / "native_t3"), sha_t5=sha(T5 / "native_t3"))
S["PF-0"]["passa"] = S["PF-0"]["sha_pf"] == S["PF-0"]["sha_t3"] == S["PF-0"]["sha_t5"]
S["PF-1"] = dict(detalhe={a: R[a].get("steps", R[a]["status"]) for a in META}, passa=all(ok(a) and R[a]["steps"] == 600 for a in META))
rel = {a: (R[a]["serina_foco_uM"] / PRE[a]["serina_foco_uM"] - 1) if ok(a) else None for a in META}
S["PF-2"] = dict(rel=rel, previsto={a: PRE[a]["serina_foco_uM"] for a in META}, obtido={a: R[a].get("serina_foco_uM") for a in META},
                 passa=all(v is not None and abs(v) <= 1e-5 for v in rel.values()))
if ok("pf_pp_r075") and ok("pf_pc_r075"):
    pp, pc = R["pf_pp_r075"]["serina_foco_uM"], R["pf_pc_r075"]["serina_foco_uM"]
    S["PF-3"] = dict(periportal_uM=pp, pericentral_uM=pc, razao_pc_pp=pc / pp, previsto=1.2787, intervalo=[1.20, 1.35],
                     denominador="media nos 40 voxels do proprio foco de cada braco, ultimo passo, duas corridas independentes",
                     exportadores_nao_criados={a: META[a]["exportadores_excluidos"] for a in META},
                     passa=1.20 <= pc / pp <= 1.35)
    K = 12.8
    S["PF-4"] = dict(K_uM=K, periportal_abaixo=pp < K, pericentral_acima=pc > K, passa=pp < K < pc)
else:
    S["PF-3"] = dict(passa=False, motivo="braco nao aceito"); S["PF-4"] = dict(passa=False, motivo="braco nao aceito")
changed = [k for k, (mt, sz) in SEALED.items()
           if not (NBP / k).exists() or (NBP / k).stat().st_mtime_ns != mt or (NBP / k).stat().st_size != sz]
led = {a: R[a].get("ledger_max_pmol") for a in META}
S["PF-5"] = dict(ledger=led, sealed_alterados=changed, n_sealed=len(SEALED),
                 hosts_excluidos={a: META[a]["hosts_excluidos"] for a in META},
                 exportadores_excluidos={a: META[a]["exportadores_excluidos"] for a in META},
                 setores={a: META[a]["setores"] for a in META},
                 passa=all(x is not None and x <= 1e-9 for x in led.values()) and not changed)
S["placar"] = f"{sum(S[f'PF-{i}']['passa'] for i in range(6))}/6"
json.dump(S, open(HERE / "SCORES_PF.json", "w"), indent=1, default=float)
for i in range(6): print(f"PF-{i}", "PASSA" if S[f"PF-{i}"]["passa"] else "FALHA")
print("placar", S["placar"])
for a in META: print(a, R[a]["status"], round(R[a].get("serina_foco_uM", float("nan")), 4), "uM no foco")
