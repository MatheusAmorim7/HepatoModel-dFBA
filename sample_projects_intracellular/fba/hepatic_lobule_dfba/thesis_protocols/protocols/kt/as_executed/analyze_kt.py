#!/usr/bin/env python3
"""Analise e pontuacao do protocolo KT (PROTOCOL_KT.md). Escreve SCORES_KT.json."""
import gzip, json, sys
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
from scenarios9 import *
from replica import read_case, simulate, VOX as VV, N
PRJ = HERE.parents[1] / "sample_projects_intracellular/fba/hepatic_lobule_dfba"
sys.path.insert(0, str(PRJ / "scripts")); from common import reaction_ids, cells_info
RX = reaction_ids(); NR = len(RX); _, vox0, seg_h, seg_v = cells_info(); NF = 25; SERF = 6
J = {k: RX.index(v) for k, v in dict(ser="EX_HC00068_s", lac="EX_HC00177_s", o2="EX_HC00017_s").items()}
A = json.load(open(HERE / "inputs/arms.json")); PRE = json.load(open(HERE / "PREFLIGHT_ARMS.json"))["arms"]
TV = np.unique(vox0[np.array(FOCUS)]); SAT = len(FOCUS) * TUMOR["qmax_pmol_h_per_cell"]
IN_RING = np.zeros(3000, bool); IN_RING[np.array(RING)] = True
FIELDS = [f.get("name") for f in ET.parse(HERE / "inputs/S_Ex/control.xml").getroot().find("finite_resource_control").findall("field")]

def diagnose(run):
    rj = json.load(open(run / "rejection.json")); v = rj["failed_voxel"]
    av = np.fromfile(run / "rejected_available.f64").reshape(2500, NF)
    occ = np.zeros(2500, bool); occ[np.unique(vox0)] = True; d = {}
    for i, n in enumerate(FIELDS):
        col = av[occ][:, i]
        if col.max() <= 0: continue
        med = float(np.median(col))
        d[n] = dict(voxel=float(av[v][i]), median=med, ratio_to_median=float(av[v][i] / med) if med > 0 else None)
    worst = min(d, key=lambda n: d[n]["ratio_to_median"])
    return dict(rejection=rj, failed_voxel=v, failed_segment=int(seg_v[v]), by_field=d, most_depleted_vs_median=worst)

out = {}
for arm, meta in A.items():
    run = HERE / "runs" / arm
    if (run / "rejection.json").exists():
        out[arm] = dict(status="REJECTED", **diagnose(run))
        print("%-7s REJEITADO passo %d voxel %d seg %d | mais esgotado: %s" % (arm, out[arm]["rejection"]["commits"],
              out[arm]["failed_voxel"], out[arm]["failed_segment"], out[arm]["most_depleted_vs_median"])); continue
    n = json.load(open(run / "summary.json"))["accepted_steps"]
    led = pd.read_csv(run / "ledger.csv"); t = pd.read_csv(run / "tumor.csv"); kin = pd.read_csv(run / "kinetic.csv")
    f = gzip.open(run / "states.f64.gz"); blk = 3 * N * NF * 8
    for _ in range(n): st = np.frombuffer(f.read(blk), "<f8").reshape(3, N, NF)[:, :, SERF]
    avail, final = st[1], st[2]
    fl = np.frombuffer(gzip.open(run / "fluxes.f64.gz").read()[-(3000 * NR * 8):], dtype="<f8").reshape(3000, NR) \
        if False else None
    g = gzip.open(run / "fluxes.f64.gz")
    for _ in range(n): fl = np.frombuffer(g.read(3000 * NR * 8), "<f8").reshape(3000, NR)
    # replica no mesmo braco (KT1)
    case = read_case(HERE / "inputs" / arm / "control.xml")
    vx = pd.read_csv(run / "hosts.csv").voxel.values
    E = np.where(IN_RING, meta["E"], 0.0)
    rq, rb, rec = simulate(case, vx, lambda C, s: E - meta["P"] * C, steps=n)
    Cv = avail[vx] / VV; Jh = fl[:, J["ser"]]
    segs = [float(-Jh[seg_h == s].mean()) for s in range(8)]
    out[arm] = dict(status="completed", steps=n, E=meta["E"], Cin=meta["Cin"], P=meta["P"], g=meta["g"],
        foco_uM=float(1e3 * avail[TV].mean() / VV), previsao_uM=PRE[arm]["foco_uM"],
        cruza_K=bool(1e3 * avail[TV].mean() / VV >= K_UM),
        replica_erro_bloco1=float(np.abs(avail - rec["available"]).max()), replica_erro_bloco2=float(np.abs(final - rq).max()),
        replica_erro_J=float(abs(kin.J_sum.iloc[-1] - rec["J_sum"][-1])),
        max_ledger_error_pmol=float(led.ledger_error_pmol.abs().max()),
        tumor_pmol_h=float(t.uptake_pmol.iloc[350:400].mean() * 3000) if n >= 400 else None,
        J_lobulo=float(Jh.sum()), J_anel_medio=float(Jh[IN_RING].mean()), J_anel_min=float(Jh[IN_RING].min()),
        J_anel_max=float(Jh[IN_RING].max()), captacao_por_segmento=segs,
        razao_seg0_seg7=float(segs[0] / segs[7]) if segs[7] != 0 else None,
        monotona_decrescente=bool(np.all(np.diff(segs) < 0)) if max(abs(x) for x in segs) > 0 else None,
        lactato_lobulo=float(fl[:, J["lac"]].sum()), O2_lobulo=float(fl[:, J["o2"]].sum()))
    out[arm]["fracao_demanda"] = out[arm]["tumor_pmol_h"] / SAT if out[arm]["tumor_pmol_h"] else None
    o = out[arm]
    print("%-7s foco %7.3f uM (prev %7.3f, %+.2f%%) cruza=%-5s | tumor %5.1f%% | J anel %+.5f | replica %.1e | ledger %.1e" % (
        arm, o["foco_uM"], o["previsao_uM"], 100 * (o["foco_uM"] / o["previsao_uM"] - 1) if o["previsao_uM"] else 0,
        o["cruza_K"], 100 * (o["fracao_demanda"] or 0), o["J_anel_medio"], o["replica_erro_bloco1"], o["max_ledger_error_pmol"]))

ok = [a for a, v in out.items() if v["status"] == "completed"]
S = {}
S["KT0"] = dict(veredito="VERIFICADA ANTES DO REGISTRO", nota="10/12 arquivos identicos ao ZU; profile.json (tempo) e summary.json (peak_RSS_kB) diferem")
S["KT1"] = dict(veredito="PASSOU" if all(out[a]["replica_erro_bloco1"] <= 1e-9 for a in ok) else "FALHOU",
                pior_erro_pmol=max((out[a]["replica_erro_bloco1"] for a in ok), default=None), limite=1e-9)
S["KT2"] = dict(veredito="PASSOU" if len(ok) == 6 else "FALHOU", completados=len(ok), de=6,
                rejeitados=[a for a in out if out[a]["status"] == "REJECTED"])
d3 = {a: 100 * (out[a]["foco_uM"] - out[a]["previsao_uM"]) / out[a]["previsao_uM"] for a in ok if out[a]["previsao_uM"] > 0}
S["KT3"] = dict(veredito="PASSOU" if all(abs(v) <= 2 for v in d3.values()) else "FALHOU", desvio_pct=d3, banda_pct=2)
if {"S_Em", "S_Ex"} <= set(ok):
    S["KT4"] = dict(veredito="PASSOU" if (not out["S_Em"]["cruza_K"]) and out["S_Ex"]["cruza_K"] else "FALHOU",
                    S_Em_uM=out["S_Em"]["foco_uM"], S_Em_cruza=out["S_Em"]["cruza_K"], S_Ex_uM=out["S_Ex"]["foco_uM"],
                    S_Ex_cruza=out["S_Ex"]["cruza_K"], K_uM=K_UM,
                    E_necessario=json.load(open(HERE / "PREFLIGHT_KT.json"))["E_needed"], vezes_o_medido="10,1-11,4x")
if "S_E141" in ok:
    r = 12.754 / out["S_E141"]["foco_uM"]
    S["KT5"] = dict(veredito="PASSOU" if 1.20 <= r <= 1.24 else "FALHOU", cinetico_uM=out["S_E141"]["foco_uM"],
                    ZU_tarefa_fixada_uM=12.754, superestimativa=r, banda=(1.20, 1.24))
if "N_E0" in ok:
    o = out["N_E0"]
    S["KT6"] = dict(veredito="PASSOU" if o["monotona_decrescente"] and 1.04 <= o["razao_seg0_seg7"] <= 1.08 else "FALHOU",
                    razao_seg0_seg7=o["razao_seg0_seg7"], monotona=o["monotona_decrescente"],
                    por_segmento=o["captacao_por_segmento"], nota="com a tarefa fixada era exatamente zero por construcao")
if "N_Em" in ok:
    m = out["N_Em"]["J_anel_medio"]
    S["KT7"] = dict(veredito="PASSOU" if -0.049 <= m <= -0.044 else "FALHOU", J_anel_medio=m, banda=(-0.049, -0.044),
                    nota="negativo = o hepatocito induzido segue consumidor liquido no plasma normal")
if {"S_Em", "S_E0"} <= set(ok):
    ds = out["S_Em"]["J_lobulo"] - out["S_E0"]["J_lobulo"]
    lac = -(out["S_Em"]["lactato_lobulo"] - out["S_E0"]["lactato_lobulo"]) / ds if ds else None
    o2 = -(out["S_Em"]["O2_lobulo"] - out["S_E0"]["O2_lobulo"]) / ds if ds else None
    S["KT8"] = dict(veredito="PASSOU" if lac and abs(lac - 1) <= .005 and abs(o2 - .61) <= .02 else "FALHOU",
                    delta_serina=ds, lactato_por_serina=lac, O2_por_serina=o2)
S["KT9"] = dict(veredito="PASSOU" if all(out[a]["max_ledger_error_pmol"] <= 1e-9 for a in ok) else "FALHOU",
                pior_ledger_pmol=max((out[a]["max_ledger_error_pmol"] for a in ok), default=None))
json.dump(dict(arms=out, scores=S), open(HERE / "SCORES_KT.json", "w"), indent=1, default=float)
print("\n== placar")
for k, v in S.items(): print("  %-4s %s" % (k, v["veredito"]))
print("\nSCORES_KT.json escrito")
