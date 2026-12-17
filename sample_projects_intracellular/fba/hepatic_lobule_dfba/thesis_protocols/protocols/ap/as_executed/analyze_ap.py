#!/usr/bin/env python3
"""Analise e pontuacao do protocolo AP (PROTOCOL_AP.md). Escreve SCORES_AP.json.
Inclui o diagnostico de AP2: as rejeicoes persistem com TODOS os estoques infinitos?"""
import gzip, json, logging, sys
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np, pandas as pd, cobra
from cobra.util.array import create_stoichiometric_matrix
from scipy import sparse
from scipy.optimize import linprog
logging.disable(50)
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
from scenarios10 import *
from replica import read_case, simulate, VOX as VV, N
PRJ = HERE.parents[1] / "sample_projects_intracellular/fba/hepatic_lobule_dfba"
sys.path.insert(0, str(PRJ / "scripts")); from common import reaction_ids
RX = reaction_ids(); NR = len(RX); NF = 25; SERF = 6
Jc = {k: RX.index(v) for k, v in dict(ser="EX_HC00068_s", lac="EX_HC00177_s", o2="EX_HC00017_s", urea="EX_HC00089_s").items()}
A = json.load(open(HERE / "inputs/arms.json"))
root = ET.parse(HERE / "inputs/FEL_U021/control.xml").getroot().find("finite_resource_control")
FIELDS = [f.get("name") for f in root.findall("field")]
NCOLS = [(f.get("name"), RX.index(f.get("reaction")), float(f.get("N"))) for f in root.findall("field") if float(f.get("N")) > 0]
TV = np.unique(VOX[np.array(FOCUS)]); SAT = len(FOCUS) * TUMOR["qmax_pmol_h_per_cell"]
R = np.zeros(3000, bool); R[np.array(RING)] = True
# --- LP por hospedeiro, com estoques IRRELEVANTES (so limites) : o teste de AP2 ---
M = cobra.io.read_sbml_model(str(PRJ / "config/host_atpm21.6.xml"))
S = sparse.csr_matrix(create_stoichiometric_matrix(M)); n = len(RX); Ji = {r: i for i, r in enumerate(RX)}
B0 = np.fromfile(HERE.parent / "lobule_tumor_serine_focus_2026_12_07/runs/T0_control/bounds.f64").reshape(3000, n, 2)
def feas_host(h, g, U, s):
    b = B0[h].copy()
    for r in NIN: b[Ji[r], 0] *= g
    for r in NOUT: b[Ji[r], 1] *= g
    b[Ji["EX_HC00089_s"]] = [U, U]; b[Ji["EX_HC00068_s"]] = (s, s)
    return linprog(np.zeros(n), A_eq=S, b_eq=np.zeros(S.shape[0]), bounds=b, method="highs-ds").status == 0

out = {}
for arm, meta in A.items():
    run = HERE / "runs" / arm
    if not (run / "summary.json").exists() and not (run / "rejection.json").exists():
        print("%-15s (ainda nao terminou)" % arm); continue
    t = np.array(ARMS[arm]["tasks"])
    if (run / "rejection.json").exists():
        rj = json.load(open(run / "rejection.json")); v = rj["failed_voxel"]
        hosts_v = [c for c in range(3000) if VOX[c] == v]
        # AP2: o mesmo LP por hospedeiro, SEM qualquer limite de estoque
        sem_estoque = [bool(feas_host(h, meta["g"], float(t[h]), meta["E"] if R[h] else 0.0)) for h in hosts_v]
        out[arm] = dict(status="REJEITADO", commits=rj["commits"], failed_voxel=v, segmento=int(SEG_V[v]),
            hosts_no_voxel=len(hosts_v), viavel_sem_estoque=sem_estoque,
            persiste_sem_estoque=bool(not all(sem_estoque)),
            smax_anel_min=meta["smax_anel_min"], E=meta["E"], margem_pct=meta["margem_pct"],
            previsao=meta["previsao"])
        print("%-15s REJEITADO commits=%d voxel %d seg %d | viavel sem estoque? %s -> inviabilidade %s"
              % (arm, rj["commits"], v, SEG_V[v], sem_estoque,
                 "PERSISTE (limite por hospedeiro)" if out[arm]["persiste_sem_estoque"] else "desaparece (disputa de estoque)"))
        continue
    nsteps = json.load(open(run / "summary.json"))["accepted_steps"]
    led = pd.read_csv(run / "ledger.csv"); tum = pd.read_csv(run / "tumor.csv"); kin = pd.read_csv(run / "kinetic.csv")
    f = gzip.open(run / "states.f64.gz"); blk = 3 * N * NF * 8
    for _ in range(nsteps): st = np.frombuffer(f.read(blk), "<f8").reshape(3, N, NF)[:, :, SERF]
    avail, final = st[1], st[2]
    g_ = gzip.open(run / "fluxes.f64.gz")
    for _ in range(nsteps): fl = np.frombuffer(g_.read(3000 * NR * 8), "<f8").reshape(3000, NR)
    case = read_case(HERE / "inputs" / arm / "control.xml"); vx = pd.read_csv(run / "hosts.csv").voxel.values
    E = np.where(R, meta["E"], 0.0)
    rq, rb, rec = simulate(case, vx, lambda C, s: E - meta["P"] * C, steps=nsteps)
    capt = sum(max(0.0, -fl[:, j].sum() * Nat) for _, j, Nat in NCOLS)
    out[arm] = dict(status="completa", steps=nsteps, E=meta["E"], g=meta["g"], U=meta["U_mean"], gene=meta["gene"],
        foco_uM=float(1e3 * avail[TV].mean() / VV), cruza_K=bool(1e3 * avail[TV].mean() / VV >= K_UM),
        replica_erro=float(np.abs(avail - rec["available"]).max()),
        max_ledger_error_pmol=float(led.ledger_error_pmol.abs().max()),
        tumor_pmol_h=float(tum.uptake_pmol.iloc[350:400].mean() * 3000), J_liquido=float(kin.J_sum.iloc[-1]),
        J_bruto=float(kin.J_export_sum.iloc[-1]), N_captado_por_host=capt / 3000, teto_N_por_host=0.4315 * meta["g"],
        uso_do_teto_N=capt / 3000 / (0.4315 * meta["g"]), lactato=float(fl[:, Jc["lac"]].sum()), O2=float(fl[:, Jc["o2"]].sum()),
        smax_anel_min=meta["smax_anel_min"], margem_pct=meta["margem_pct"], previsao=meta["previsao"])
    o = out[arm]
    print("%-15s foco %8.4f uM cruza=%-5s | tumor %5.1f%% | N usado %.4f/%.4f = %5.1f%% do teto | replica %.1e | ledger %.1e"
          % (arm, o["foco_uM"], o["cruza_K"], 100 * o["tumor_pmol_h"] / SAT, o["N_captado_por_host"],
             o["teto_N_por_host"], 100 * o["uso_do_teto_N"], o["replica_erro"], o["max_ledger_error_pmol"]))

if len(out) < len(A): json.dump(dict(arms=out, parcial=True), open(HERE / "SCORES_AP.json", "w"), indent=1, default=float); print("\n(parcial)"); sys.exit(0)
okc = [a for a, v in out.items() if v["status"] == "completa"]; rej = [a for a, v in out.items() if v["status"] == "REJEITADO"]
esperado_ok = [a for a in A if A[a]["previsao"] == "completa"]; esperado_rej = [a for a in A if A[a]["previsao"] == "REJEITADO"]
Sc = {}
Sc["AP0"] = dict(veredito="PASSOU" if sorted(okc) == sorted(esperado_ok) and sorted(rej) == sorted(esperado_rej) else "FALHOU",
                 completaram=sorted(okc), rejeitados=sorted(rej), previsto_completa=sorted(esperado_ok), previsto_rejeitado=sorted(esperado_rej))
Sc["AP1"] = dict(veredito="PASSOU" if all(out[a]["commits"] == 0 for a in rej) else "FALHOU", commits={a: out[a]["commits"] for a in rej})
Sc["AP2"] = dict(veredito="PASSOU" if all(out[a]["persiste_sem_estoque"] for a in rej) else "FALHOU",
                 persiste={a: out[a]["persiste_sem_estoque"] for a in rej},
                 nota="oposto da assinatura {oxigenio, amonia} do protocolo VO")
ec = [a for a in okc if abs(out[a]["E"] - E_CROSS) < 1e-12]
vals = [out[a]["foco_uM"] for a in ec]
Sc["AP3"] = dict(veredito="PASSOU" if vals and (max(vals) - min(vals)) <= 1e-3 and abs(np.mean(vals) - 12.761) <= 2e-2 else "FALHOU",
                 bracos=ec, foco_uM={a: out[a]["foco_uM"] for a in ec}, dispersao=float(max(vals) - min(vals)) if vals else None)
if "FEL_U021_Em" in okc:
    Sc["AP4"] = dict(veredito="PASSOU" if abs(out["FEL_U021_Em"]["foco_uM"] - 1.127) <= 2e-2 else "FALHOU",
                     foco_uM=out["FEL_U021_Em"]["foco_uM"], KT_S_Em_uM=1.127, nota="orcamento de N 1,7x menor que o do KT")
if "FEL_U021" in okc:
    Sc["AP5"] = dict(veredito="PASSOU" if out["FEL_U021"]["uso_do_teto_N"] >= 0.99 else "FALHOU",
                     uso_do_teto={a: out[a]["uso_do_teto_N"] for a in okc})
if {"FEL_U021", "FEL_U021_Em"} <= set(okc):
    dl = -(out["FEL_U021"]["lactato"] - out["FEL_U021_Em"]["lactato"]); do = -(out["FEL_U021"]["O2"] - out["FEL_U021_Em"]["O2"])
    dliq = out["FEL_U021"]["J_liquido"] - out["FEL_U021_Em"]["J_liquido"]; dbru = out["FEL_U021"]["J_bruto"] - out["FEL_U021_Em"]["J_bruto"]
    Sc["AP6"] = dict(veredito="PASSOU" if abs(dl / dliq - 1) <= .005 and abs(do / dbru - .610) <= .02 else "FALHOU",
                     lactato_por_serina_liquida=dl / dliq, O2_por_serina_bruta=do / dbru)
Sc["AP7"] = dict(veredito="PASSOU" if all(out[a]["replica_erro"] <= 1e-9 for a in okc) else "FALHOU",
                 pior=max(out[a]["replica_erro"] for a in okc))
Sc["AP8"] = dict(veredito="PASSOU" if all(out[a]["max_ledger_error_pmol"] <= 1e-9 for a in okc) else "FALHOU",
                 pior=max(out[a]["max_ledger_error_pmol"] for a in okc))
Sc["AP9"] = dict(veredito="PASSOU (analitico)", fonte="PROPAGACAO.json", nota="nenhum metodo de corpo inteiro vira viavel; o arteriovenoso nunca deixa de ser")
json.dump(dict(arms=out, scores=Sc), open(HERE / "SCORES_AP.json", "w"), indent=1, default=float)
print("\n== placar")
for k, v in Sc.items(): print("  %-4s %s" % (k, v["veredito"]))
print("\nSCORES_AP.json escrito")
