#!/usr/bin/env python3
"""Analise e pontuacao do protocolo NH (PROTOCOL_NH.md). Escreve SCORES_NH.json.
Inclui o diagnostico de rejeicao por ranking de campo, previsto em NH4/NH5/NH8."""
import gzip, hashlib, json, sys
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); from scenarios7 import *
ROOT = HERE.parents[1]; PRJ = ROOT / "sample_projects_intracellular/fba/hepatic_lobule_dfba"
sys.path.insert(0, str(PRJ / "scripts")); from common import reaction_ids, cells_info
RX = reaction_ids(); NR = len(RX); _, vox, seg_h, seg_v = cells_info(); NF = 25; SERF = 6
J = {k: RX.index(v) for k, v in dict(ser="EX_HC00068_s", lac="EX_HC00177_s", o2="EX_HC00017_s").items()}
A = json.load(open(HERE / "inputs/arms.json")); TV = np.unique(vox[np.array(FOCUS)])
SAT = len(FOCUS) * TUMOR["qmax_pmol_h_per_cell"]
FIELDS = [f.get("name") for f in ET.parse(HERE / "inputs/U045_on/control.xml").getroot().find("finite_resource_control").findall("field")]
def tail(path, blk, n):
    f = gzip.open(path)
    for i in range(n): b = f.read(blk)
    return b
def diagnose(run):
    """NH4/NH5/NH8: posicao do voxel que falhou, por campo, entre os ocupados."""
    rj = json.load(open(run / "rejection.json")); v = rj["failed_voxel"]
    av = np.fromfile(run / "rejected_available.f64").reshape(2500, NF)
    occ = np.zeros(2500, bool); occ[np.unique(vox)] = True
    d = {}
    for i, n in enumerate(FIELDS):
        col = av[occ][:, i]
        if col.max() <= 0: continue
        med = float(np.median(col))
        d[n] = dict(voxel=float(av[v][i]), median=med, rank=int((col < av[v][i]).sum()),
                    n_occupied=int(occ.sum()), ratio_to_median=float(av[v][i] / med) if med > 0 else None)
    worst = min(d, key=lambda n: d[n]["ratio_to_median"])
    return dict(rejection=rj, failed_voxel=v, failed_segment=int(seg_v[v]), by_field=d,
                most_depleted_vs_median=worst, O2_ratio_to_median=d["oxygen"]["ratio_to_median"])
out = {}
for arm, meta in A.items():
    run = HERE / "runs" / arm
    m = {k: v for k, v in meta.items() if k != "hosts"}
    if (run / "rejection.json").exists():
        out[arm] = dict(m, status="REJECTED", **diagnose(run)); print("%-10s REJEITADO passo %d voxel %d seg %d | mais esgotado: %s | O2/mediana %.3f" % (
            arm, out[arm]["rejection"]["commits"], out[arm]["failed_voxel"], out[arm]["failed_segment"],
            out[arm]["most_depleted_vs_median"], out[arm]["O2_ratio_to_median"])); continue
    n = json.load(open(run / "summary.json"))["accepted_steps"]; led = pd.read_csv(run / "ledger.csv"); t = pd.read_csv(run / "tumor.csv")
    st = np.frombuffer(tail(run / "states.f64.gz", 3 * 2500 * NF * 8, n), dtype="<f8").reshape(3, 2500, NF)[1]
    fl = np.frombuffer(tail(run / "fluxes.f64.gz", 3000 * NR * 8, n), dtype="<f8").reshape(3000, NR)
    c = float(st[TV, SERF].mean() / .008); u = float(t.uptake_pmol.iloc[350:400].mean() * 3000)
    tot = meta["total_unit_hosts"]
    out[arm] = dict(m, status="completed", steps=n, max_ledger_error_pmol=float(led.ledger_error_pmol.abs().max()),
        focus_tissue_serine_uM=c * 1000, crosses_K=bool(c * 1000 >= K_UM),
        uM_per_unit_host=(c * 1000 / tot) if tot > 0 else None, tumor_uptake_pmol_h=u, tumor_fraction_of_demand=u / SAT,
        converged=float(t.uptake_pmol.iloc[300:350].mean() / t.uptake_pmol.iloc[350:400].mean()),
        lobule_serine_export_units=float(fl[:, J["ser"]].sum()),
        hosts_at_task=int((np.abs(fl[:, J["ser"]] - meta["task"]) < 1e-12).sum()) if meta["export"] else None,
        lobule_lactate_units=float(fl[:, J["lac"]].sum()), lobule_O2_units=float(fl[:, J["o2"]].sum()))
    print("%-10s U=%.2f g=%.3f  tecido=%7.3f uM cruza=%s  capta=%.1f%%  ledger=%.1e" % (
        arm, meta["urea_all_hosts"], meta["g"], out[arm]["focus_tissue_serine_uM"], out[arm]["crosses_K"],
        100 * out[arm]["tumor_fraction_of_demand"], out[arm]["max_ledger_error_pmol"]))
# NH7: custo marginal com referencia CASADA no mesmo (g,U) — o que faltou no NU6
mc = {}
for U in (0.60, 1.00):
    on, off = "U%03d_on" % round(U * 100), "U%03d_off" % round(U * 100)
    if out.get(on, {}).get("status") != "completed" or out.get(off, {}).get("status") != "completed": continue
    a = np.frombuffer(tail(HERE / "runs" / on / "fluxes.f64.gz", 3000 * NR * 8, out[on]["steps"]), dtype="<f8").reshape(3000, NR)
    b = np.frombuffer(tail(HERE / "runs" / off / "fluxes.f64.gz", 3000 * NR * 8, out[off]["steps"]), dtype="<f8").reshape(3000, NR)
    d = a - b; ds = float(d[:, J["ser"]].sum())
    mc["U%03d" % round(U * 100)] = dict(delta_serine=ds, lactate_per_serine=float(-d[:, J["lac"]].sum() / ds),
                                        O2_per_serine=float(-d[:, J["o2"]].sum() / ds))
out["NH7_marginal_cost_matched_reference"] = mc
print("\nNH7 lactato por serina (referencia casada):", {k: round(v["lactate_per_serine"], 4) for k, v in mc.items()})
p = json.load(open(HERE / "protocol.json"))["protected"]
out["protected_changed"] = [k for k, v in p.items() if hashlib.sha256((ROOT / k).read_bytes()).hexdigest() != v]
out["accepted"] = [a for a in A if out[a]["status"] == "completed"]
out["rejected"] = [a for a in A if out[a]["status"] == "REJECTED"]
print("aceitos:", out["accepted"], "| rejeitados:", out["rejected"])
print("protegidos alterados:", out["protected_changed"])
(HERE / "SCORES_NH.json").write_text(json.dumps(out, indent=1))
