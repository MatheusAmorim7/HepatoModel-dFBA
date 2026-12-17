#!/usr/bin/env python3
"""Analise e pontuacao do protocolo IL (PROTOCOL_NU.md). Escreve SCORES_NU.json."""
import gzip, hashlib, json, sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); from scenarios5 import *
from scenarios5 import PAIRS, SMAX
ROOT = HERE.parents[1]; PRJ = ROOT / "sample_projects_intracellular/fba/hepatic_lobule_dfba"
sys.path.insert(0, str(PRJ / "scripts")); from common import reaction_ids, cells_info
RX = reaction_ids(); NR = len(RX); _, vox, seg_h, seg_v = cells_info(); NF = 25; SERF = 6
J = {k: RX.index(v) for k, v in dict(ser="EX_HC00068_s", lac="EX_HC00177_s", o2="EX_HC00017_s").items()}
A = json.load(open(HERE / "inputs/arms.json")); TV = np.unique(vox[np.array(FOCUS)]); PLASMA, DT = 16.125, 0.02
SAT = len(FOCUS) * TUMOR["qmax_pmol_h_per_cell"]; PRE = json.load(open(HERE / "PREFLIGHT.json"))
def tail(path, blk, n):
    f = gzip.open(path)
    for i in range(n): b = f.read(blk)
    return b
out = {}
for arm, meta in A.items():
    run = HERE / "runs" / arm
    if (run / "rejection.json").exists():
        rj = json.load(open(run / "rejection.json")); out[arm] = dict(meta, status="REJECTED", step=rj["commits"]); continue
    n = json.load(open(run / "summary.json"))["accepted_steps"]; led = pd.read_csv(run / "ledger.csv"); t = pd.read_csv(run / "tumor.csv")
    st = np.frombuffer(tail(run / "states.f64.gz", 3 * 2500 * NF * 8, n), dtype="<f8").reshape(3, 2500, NF)[1]
    fl = np.frombuffer(tail(run / "fluxes.f64.gz", 3000 * NR * 8, n), dtype="<f8").reshape(3000, NR)
    c = float(st[TV, SERF].mean() / .008); u = float(t.uptake_pmol.iloc[350:400].mean() * 3000)
    tot = meta["total_unit_hosts"]
    m = {k: v for k, v in meta.items() if k != "hosts"}
    out[arm] = dict(m, status="completed", steps=n, max_ledger_error_pmol=float(led.ledger_error_pmol.abs().max()),
        focus_tissue_serine_uM=c * 1000, crosses_K=bool(c * 1000 >= K_UM),
        uM_per_unit_host=c * 1000 / tot, tumor_uptake_pmol_h=u, tumor_fraction_of_demand=u / SAT,
        predicted_tissue_uM=[PRE["arms"][arm]["predicted_tissue_uM"]]*2,
        converged=float(t.uptake_pmol.iloc[300:350].mean() / t.uptake_pmol.iloc[350:400].mean()),
        lobule_serine_export_units=float(fl[:, J["ser"]].sum()),
        hosts_at_task=int((np.abs(fl[:, J["ser"]] - meta["s_max"]) < 1e-12).sum()),
        lobule_lactate_units=float(fl[:, J["lac"]].sum()))
    print("%-10s tot=%6.2f tecido=%7.3f uM (prev %.2f-%.2f) cruza=%s  %.4f uM/unidade  capta=%.1f%%" % (
        arm, tot, out[arm]["focus_tissue_serine_uM"], *out[arm]["predicted_tissue_uM"],
        out[arm]["crosses_K"], out[arm]["uM_per_unit_host"], 100 * out[arm]["tumor_fraction_of_demand"]))
# IL8: custo marginal, contra o braco DS D00_E0 (mesmo cenario, plasma zero, sem exportacao)
REF = np.frombuffer(tail(HERE.parent / "lobule_diet_serine_regime_2026_12_07/runs/D00_E0/fluxes.f64.gz", 3000 * NR * 8, 400), dtype="<f8").reshape(3000, NR)
mc = {}
for arm in A:
    if out[arm]["status"] != "completed": continue
    fl = np.frombuffer(tail(HERE / "runs" / arm / "fluxes.f64.gz", 3000 * NR * 8, 400), dtype="<f8").reshape(3000, NR)
    d = fl - REF; ds = d[:, J["ser"]].sum()
    mc[arm] = dict(delta_serine=float(ds), lactate_per_serine=float(-d[:, J["lac"]].sum() / ds), O2_per_serine=float(-d[:, J["o2"]].sum() / ds))
out["IL8_marginal_cost_vs_D00_E0"] = mc
print("IL8 lactato por serina:", sorted({round(v["lactate_per_serine"], 4) for v in mc.values()}))

# NU: coeficiente, cruzamento e hepatocitos necessarios por par
co={a:out[a]["uM_per_unit_host"] for a in A if out[a]["status"]=="completed"}
out["coefficient_uM_per_unit_host"]=co
out["NU3_coefficient_range"]=[min(co.values()),max(co.values())]
out["crosses_K"]={a:out[a]["crosses_K"] for a in A if out[a]["status"]=="completed"}
k_hi,k_lo=max(co.values()),min(co.values())
out["hosts_needed_by_pair"]={pk:[K_UM/k_hi/pv["s_max"],K_UM/k_lo/pv["s_max"]] for pk,pv in PAIRS.items() if pv["s_max"]>1e-3}
out["lobule_fraction_by_pair"]={k:[x/3000 for x in v] for k,v in out["hosts_needed_by_pair"].items()}
p=json.load(open(HERE/"protocol.json"))["protected"]
out["protected_changed"]=[k for k,v in p.items() if hashlib.sha256((ROOT/k).read_bytes()).hexdigest()!=v]
print("\ncruza 13 uM:",json.dumps(out["crosses_K"]))
print("coeficiente: %.4f a %.4f uM por unidade-host"%tuple(out["NU3_coefficient_range"]))
print("hepatocitos para cruzar, por par:")
for k,v in out["hosts_needed_by_pair"].items(): print("   %-7s %5.0f a %5.0f (%.0f%% a %.0f%% do lobulo)"%(k,v[0],v[1],100*v[0]/3000,100*v[1]/3000))
print("protegidos alterados:",out["protected_changed"])
(HERE/"SCORES_NU.json").write_text(json.dumps(out,indent=1))
