#!/usr/bin/env python3
"""Pontua SX-0..SX-6 (PROTOCOL_SX.md). Escreve SCORES_SX.json. Nada e reparado: rejeicao e resultado."""
import gzip, hashlib, json, re, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; NB = HERE.parent; NBP = NB.parent
T3, T5 = NB / "lobule_tumor_t3_2026_12_11", NB / "lobule_tumor_t5_2026_12_11"
sys.path.insert(0, str(HERE)); from replica import read_case, VOX, N
META = {k: v for k, v in json.load(open(HERE / "inputs/arms.json")).items() if not k.startswith("_")}
SEALED = json.load(open(HERE / "sealed_mtimes.json")); PRE = json.load(open(HERE / "PREFLIGHT_SX.json"))["previsao"]
REF = json.load(open(HERE / "REFERENCIA_T5.json"))
F = read_case(HERE / "inputs/sx_r075_E100/control.xml")["fields"]; NF = len(F); fo, fs = F.index("oxygen"), F.index("serine"); BLK = 3 * N * NF * 8
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def tvox(xml):
    b = re.search(r'<tumor_network [^>]*>(.*?)</tumor_network>', Path(xml).read_text(), re.S).group(1)
    return [int(v) for v in re.findall(r'<voxel id="(\d+)"', b)]


F41 = tvox(HERE / "inputs/sx_r075_E100/control.xml")


def status(d):
    if (d / "rejection.json").exists(): return dict(status="rejected", **json.load(open(d / "rejection.json")))
    if (d / "summary.json").exists(): return dict(status="accepted", steps=json.load(open(d / "summary.json"))["accepted_steps"])
    return dict(status="not_executed")


def summ(run, xml):
    n = json.load(open(run / "summary.json"))["accepted_steps"]
    with gzip.open(run / "states.f64.gz") as f:
        f.seek((n - 1) * BLK); b = np.frombuffer(f.read(BLK), "<f8").reshape(3, N, NF)[1]
    tv = tvox(xml)
    return dict(serina_foco_uM=float(1e3 * b[tv, fs].mean() / VOX), serina_F41_uM=float(1e3 * b[F41, fs].mean() / VOX),
                O2_foco_media_uM=float(1e3 * b[tv, fo].mean() / VOX), O2_foco_min_uM=float(1e3 * b[tv, fo].min() / VOX), voxels_foco=len(tv))


S, R = {}, {}
for a in META:
    d = HERE / "runs" / a; R[a] = status(d)
    if R[a]["status"] == "accepted":
        R[a].update(summ(d, HERE / "inputs" / a / "control.xml"))
        R[a]["ledger_max_pmol"] = float(pd.read_csv(d / "ledger.csv").ledger_error_pmol.abs().max())
        if (d / "kinetic.csv").exists(): R[a]["kinetic_ultimo"] = pd.read_csv(d / "kinetic.csv").iloc[-1].to_dict()
S["bracos"] = R; S["referencia_T5_kin_pnh2_r150"] = REF
ok = lambda a: R[a]["status"] == "accepted"

S["SX-0"] = dict(sha_sx=sha(HERE / "native_t3"), sha_t3=sha(T3 / "native_t3"), sha_t5=sha(T5 / "native_t3"))
S["SX-0"]["passa"] = S["SX-0"]["sha_sx"] == S["SX-0"]["sha_t3"] == S["SX-0"]["sha_t5"]

ref = (T5 / "inputs/kin_pnh2_r150/control.xml").read_text().replace(str(T5 / "runs"), str(HERE / "runs")) \
      .replace(str(T5 / "mcf7_base.lp.txt"), str(HERE / "mcf7_base.lp.txt"))
import build_pnh as B, tempfile
with tempfile.TemporaryDirectory() as td:
    td = Path(td); x0 = B.base(HERE); C = (float(np.mean([v % 50 for v in B.focus41(x0)])), float(np.mean([v // 50 for v in B.focus41(x0)])))
    xp, _ = B.build(HERE, td, B.disk(C, 7.5), 2, 1.0)
    S["SX-1"] = dict(passa=xp == ref.replace(str(T5 / "inputs/kin_pnh2_r150"), str(td)), nota="paridade do construtor contra o T5")

S["SX-2"] = dict(detalhe={a: R[a].get("steps", R[a]["status"]) for a in META},
                 passa=all(ok(a) and R[a]["steps"] == 600 for a in META))

rel = {a: (R[a]["serina_foco_uM"] / PRE[a]["serina_foco_uM"] - 1) if ok(a) else None for a in META}
S["SX-3"] = dict(rel=rel, previsto={a: PRE[a]["serina_foco_uM"] for a in META},
                 obtido={a: R[a].get("serina_foco_uM") for a in META},
                 passa=all(v is not None and abs(v) <= 1e-5 for v in rel.values()))

if ok("sx_r075_E100") and ok("sx_r075_E075") and ok("sx_r150_E075"):
    r075 = R["sx_r075_E075"]["serina_foco_uM"] / R["sx_r075_E100"]["serina_foco_uM"]
    r150 = R["sx_r150_E075"]["serina_foco_uM"] / REF["serina_foco178_uM"]
    S["SX-4"] = dict(razao_r075=r075, razao_r150=r150, diferenca=abs(r075 - r150), previsto=dict(r075=0.74871, r150=0.74572),
                     queda_absoluta_uM=dict(r075=R["sx_r075_E100"]["serina_foco_uM"] - R["sx_r075_E075"]["serina_foco_uM"],
                                            r150=REF["serina_foco178_uM"] - R["sx_r150_E075"]["serina_foco_uM"]),
                     denominador="media nos voxels do proprio foco (41 em r075, 178 em r150), ultimo passo; r150 fator 1,00 vem da corrida do T5",
                     hipotese_da_discussao="inibir a exportacao pesaria mais no foco pequeno",
                     veredicto_relativo="falsificada se a diferenca <= 0.01", passa=abs(r075 - r150) <= 0.01)
    K = 12.8
    S["SX-5"] = dict(K_uM=K, acima_de_K={"r075_E100": R["sx_r075_E100"]["serina_foco_uM"] > K, "r075_E075": R["sx_r075_E075"]["serina_foco_uM"] > K,
                                         "r150_E100": REF["serina_foco178_uM"] > K, "r150_E075": R["sx_r150_E075"]["serina_foco_uM"] > K},
                     reserva_r075_fator=dict(intervalo=[0.75, 0.85], interpolado=round(float(K / R["sx_r075_E100"]["serina_foco_uM"]), 4)),
                     passa=(R["sx_r075_E100"]["serina_foco_uM"] > K and R["sx_r075_E075"]["serina_foco_uM"] < K
                            and REF["serina_foco178_uM"] < K and R["sx_r150_E075"]["serina_foco_uM"] < K))
else:
    S["SX-4"] = dict(passa=False, motivo="braco nao aceito"); S["SX-5"] = dict(passa=False, motivo="braco nao aceito")

changed = [k for k, (mt, sz) in SEALED.items()
           if not (NBP / k).exists() or (NBP / k).stat().st_mtime_ns != mt or (NBP / k).stat().st_size != sz]
led = {a: R[a].get("ledger_max_pmol") for a in META}
S["SX-6"] = dict(ledger=led, sealed_alterados=changed, n_sealed=len(SEALED),
                 hosts_excluidos={a: META[a]["hosts_excluidos"] for a in META},
                 passa=all(x is not None and x <= 1e-9 for x in led.values()) and not changed)
S["placar"] = f"{sum(S[f'SX-{i}']['passa'] for i in range(7))}/7"
json.dump(S, open(HERE / "SCORES_SX.json", "w"), indent=1, default=float)
for i in range(7): print(f"SX-{i}", "PASSA" if S[f"SX-{i}"]["passa"] else "FALHA")
print("placar", S["placar"])
for a in META: print(a, R[a]["status"], round(R[a].get("serina_foco_uM", float("nan")), 4), "uM no foco")
