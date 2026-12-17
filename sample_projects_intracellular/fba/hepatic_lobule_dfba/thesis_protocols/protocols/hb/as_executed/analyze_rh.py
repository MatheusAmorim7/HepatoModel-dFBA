#!/usr/bin/env python3
"""Pontua RH0-RH7 (PROTOCOL_RH.md). Referencias: corridas originais de DS, IL e NU (native_ts2). Escreve SCORES_RH.json.
Comparacao passo a passo, em fluxo (gzip), de states, fluxes e vessel nos 400 passos."""
import gzip, json, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; NB = HERE.parent
PRJ = HERE.parents[1] / "sample_projects_intracellular/fba/hepatic_lobule_dfba"
sys.path.insert(0, str(PRJ / "scripts")); from common import reaction_ids, cells_info
sys.path.insert(0, str(HERE)); from replica import read_case, VOX, N
RX = reaction_ids(); NR = len(RX); _, VOXH, SEG_H, SEG_V = cells_info(); VOXH = np.asarray(VOXH); SEG_V = np.asarray(SEG_V)
META = json.load(open(HERE / "inputs/arms.json")); K, SEG = 48, 8; O2C = RX.index("EX_HC00017_s")
BETA, BF = 107.45239901452385, 185.58272714080113; RATIO = (1 + BETA) / (1 + BF)
SEALED = json.load(open(HERE / "sealed_mtimes.json"))

def stream(path, block):
    with gzip.open(path) as f:
        while True:
            b = f.read(block)
            if not b: return
            yield np.frombuffer(b, "<f8")

def compare(run, ref, NF, fo):
    """max |diff| por passo; O2 separado dos demais campos/linhas. Retorna dicionario de maximos."""
    out = {}
    for fn, blk, shape in (("states.f64.gz", 3 * N * NF * 8, (3, N, NF)), ("vessel.f64.gz", NF * K * 8, (NF, K)), ("fluxes.f64.gz", 3000 * NR * 8, (3000, NR))):
        mx_other = mx_o2 = 0.0; mx_rel = 0.0; n = 0
        for a, b in zip(stream(run / fn, blk), stream(ref / fn, blk)):
            a = a.reshape(shape); b = b.reshape(shape); n += 1
            if fn == "states.f64.gz":
                m = np.ones(NF, bool); m[fo] = False; d = np.abs(a - b)
                mx_other = max(mx_other, float(d[:, :, m].max())); mx_o2 = max(mx_o2, float(d[:, :, fo].max()))
                mx_rel = max(mx_rel, float((d[:, :, m] / np.maximum(1.0, np.abs(b[:, :, m]))).max()))
            elif fn == "vessel.f64.gz":
                m = np.ones(NF, bool); m[fo] = False; d = np.abs(a - b)
                mx_other = max(mx_other, float(d[m].max())); mx_o2 = max(mx_o2, float(d[fo].max()))
                mx_rel = max(mx_rel, float((d[m] / np.maximum(1.0, np.abs(b[m]))).max()))
            else:
                d = np.abs(a - b); mx_other = max(mx_other, float(d.max())); mx_rel = max(mx_rel, float((d / np.maximum(1.0, np.abs(b))).max()))
        out[fn] = dict(passos_comparados=n, max_abs_nao_O2=mx_other, max_rel_nao_O2=mx_rel, max_abs_O2=(mx_o2 if fn != "fluxes.f64.gz" else None))
    return out

def last(path, block, n):
    f = gzip.open(path)
    for _ in range(n): b = f.read(block)
    return b

def metrics(d, xml):
    if (d / "rejection.json").exists(): r = json.load(open(d / "rejection.json")); return dict(status="rejected", kind=r["kind"], voxel=r["failed_voxel"], commits=r["commits"])
    if not (d / "summary.json").exists(): return dict(status="not_executed")
    c = read_case(xml); NF = len(c["fields"]); n = json.load(open(d / "summary.json"))["accepted_steps"]
    st = np.frombuffer(last(d / "states.f64.gz", 3 * N * NF * 8, n), "<f8").reshape(3, N, NF)
    fl = np.frombuffer(last(d / "fluxes.f64.gz", 3000 * NR * 8, n), "<f8").reshape(3000, NR)
    ves = np.frombuffer(last(d / "vessel.f64.gz", NF * K * 8, n), "<f8").reshape(NF, K)
    av = st[1]; fs, fo = c["fields"].index("serine"), c["fields"].index("oxygen"); TV = np.array(sorted(c["tumor"]["voxels"])); occ = np.unique(VOXH)
    cin = c["inlets"]["oxygen"]; rel = [float(ves[fo, s::SEG].mean() / cin) for s in range(SEG)]; o2t = av[:, fo] / VOX
    return dict(status="accepted", steps=n, foco_serina_uM=float(1e3 * av[TV, fs].mean() / VOX), consumo_O2=float(-fl[:, O2C].sum()),
                extracao_vaso=1 - rel[-1], O2_tecido_PC_PP=float(o2t[occ][SEG_V[occ] == 7].mean() / o2t[occ][SEG_V[occ] == 0].mean()),
                ledger_max_pmol=float(pd.read_csv(d / "ledger.csv").ledger_error_pmol.abs().max()))

R, CMP = {}, {}
for a, m in META.items():
    src = NB / m["protocolo"]; ref = src / "runs" / m["rotulo"]; run = HERE / "runs" / a
    NF = len(read_case(HERE / "inputs" / a / "control.xml")["fields"]); fo = read_case(HERE / "inputs" / a / "control.xml")["fields"].index("oxygen")
    if a.startswith("PAR"):
        ok = {}
        for fn, blk in (("states.f64.gz", 3 * N * NF * 8), ("fluxes.f64.gz", 3000 * NR * 8), ("vessel.f64.gz", NF * K * 8)):
            x = gzip.open(run / fn).read() if (run / "summary.json").exists() else b""; y = gzip.open(ref / fn).read(20 * blk); ok[fn] = len(x) == 20 * blk and x == y
        CMP[a] = ok; continue
    R[a] = metrics(run, HERE / "inputs" / a / "control.xml"); R[a + "|original"] = metrics(ref, src / "inputs" / m["rotulo"] / "control.xml")
    if R[a]["status"] == "accepted": CMP[a] = compare(run, ref, NF, fo)
S = {"resultados": R, "comparacao": CMP}
ARMS = [a for a in META if not a.startswith("PAR")]
S["RH0"] = dict(detalhe={a: CMP[a] for a in META if a.startswith("PAR")}, passa=all(all(CMP[a].values()) for a in META if a.startswith("PAR")))
S["RH1"] = dict(detalhe={a: (R[a]["status"], R[a].get("steps")) for a in ARMS}, passa=all(R[a]["status"] == "accepted" and R[a]["steps"] == 400 for a in ARMS))
fx = {a: CMP[a]["fluxes.f64.gz"] for a in ARMS if a in CMP}
S["RH2"] = dict(detalhe=fx, passa=len(fx) == len(ARMS) and all(v["passos_comparados"] == 400 and v["max_rel_nao_O2"] <= 1e-9 for v in fx.values()))
nf = {a: {k: CMP[a][k] for k in ("states.f64.gz", "vessel.f64.gz")} for a in ARMS if a in CMP}
S["RH3"] = dict(detalhe=nf, passa=len(nf) == len(ARMS) and all(v[k]["passos_comparados"] == 400 and v[k]["max_rel_nao_O2"] <= 1e-9 for v in nf.values() for k in v))
h4 = {}
for a in ARMS:
    x, o = R[a], R[a + "|original"]
    h4[a] = dict(serina=x.get("foco_serina_uM"), original=o.get("foco_serina_uM"), desvio_rel=(abs(x["foco_serina_uM"] / o["foco_serina_uM"] - 1) if x["status"] == "accepted" else None),
                 cruza_K=(x["foco_serina_uM"] >= 13.0 if x["status"] == "accepted" else None), cruza_K_original=o["foco_serina_uM"] >= 13.0)
ds = {}
for D in ("D98", "D15"):
    e0, ec = R.get(f"{D}_E0_hb", {}), R.get(f"{D}_Ec_hb", {})
    if e0.get("status") == ec.get("status") == "accepted":
        ds[D] = dict(ganho_export=ec["foco_serina_uM"] / e0["foco_serina_uM"] - 1,
                     ganho_export_original=R[f"{D}_Ec_hb|original"]["foco_serina_uM"] / R[f"{D}_E0_hb|original"]["foco_serina_uM"] - 1)
S["RH4"] = dict(detalhe=h4, ganho_export_DS=ds, passa=all(v["desvio_rel"] is not None and v["desvio_rel"] <= 1e-9 and v["cruza_K"] == v["cruza_K_original"] for v in h4.values()))
h5 = {a: dict(extracao=R[a].get("extracao_vaso"), extracao_original=R[a + "|original"]["extracao_vaso"],
              razao=(R[a]["extracao_vaso"] / R[a + "|original"]["extracao_vaso"] if R[a]["status"] == "accepted" else None), razao_prevista=RATIO,
              O2_tecido_PC_PP=R[a].get("O2_tecido_PC_PP"), O2_tecido_PC_PP_original=R[a + "|original"]["O2_tecido_PC_PP"],
              consumo_var_rel=(R[a]["consumo_O2"] / R[a + "|original"]["consumo_O2"] - 1 if R[a]["status"] == "accepted" else None)) for a in ARMS}
S["RH5"] = dict(detalhe=h5, passa=all(v["razao"] is not None and abs(v["razao"] - RATIO) <= 0.01 and v["O2_tecido_PC_PP"] > v["O2_tecido_PC_PP_original"] for v in h5.values()))
led = {a: R[a].get("ledger_max_pmol") for a in ARMS}
S["RH6"] = dict(detalhe=led, passa=all(v is not None and v <= 1e-9 for v in led.values()))
chg = {}
for f, (mt, sz) in SEALED.items():
    p = NB.parent / f; st = p.stat();
    if st.st_mtime_ns != mt or st.st_size != sz: chg[f] = dict(mtime_antes=mt, mtime_depois=st.st_mtime_ns)
S["RH7"] = dict(arquivos_verificados=len(SEALED), alterados=chg, passa=len(chg) == 0)
keys = [f"RH{i}" for i in range(8)]; S["placar"] = f"{sum(S[k]['passa'] for k in keys)}/8"
json.dump(S, open(HERE / "SCORES_RH.json", "w"), indent=1, default=float)
for k in keys: print(k, "PASSA" if S[k]["passa"] else "FALHA")
print("placar", S["placar"])
