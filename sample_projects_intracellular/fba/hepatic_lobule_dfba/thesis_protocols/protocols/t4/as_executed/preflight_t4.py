#!/usr/bin/env python3
"""Pre-voo T4: replica offline do campo serina (replica.Transport + tarefa fixa por host + tumor no teto MCF7 x C/(K+C)).
1) valida contra corridas aceitas do motor (T2 perf e T3 pnh, ambos com vaso em todo voxel);
2) preve os bracos novos (pnh com 2 celulas/voxel; perf com 4 celulas/voxel).
Hipotese da replica: a captacao de serina do tumor fica no teto cinetico (T2-7: 100% em fel perf) e no limite de estoque."""
import gzip, json, sys, numpy as np, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parent; NB = HERE.parent; sys.path.insert(0, str(HERE))
from replica import read_case, Transport, N, K, VOX
from tumor_offline import NET, KSER, GDW
import re
T2, T3 = NB / "lobule_tumor_network_2026_12_10", NB / "lobule_tumor_t3_2026_12_11"
LBSER = -NET["lb"][NET["ids"].index("R_EX_ser_L_e")]          # teto medido, mmol/gDW/h (positivo)
def tvox(xml):
    b = re.search(r'<tumor_network [^>]*>(.*?)</tumor_network>', Path(xml).read_text(), re.S).group(1)
    return np.array([int(v) for v in re.findall(r'<voxel id="(\d+)"', b)]), np.array([float(c) for c in re.findall(r'<voxel id="\d+" cells="([^"]+)"', b)])
def simulate(xml, hosts_csv, cells_override=None, start=200):
    case = read_case(xml); f = case["fields"].index("serine"); dt = case["dt"]
    T = Transport(dt, case["ge"], case["gw"], case["plasma"], case["Vb"], case["node_map"])
    Cin = case["inlets"].get("serine", 0.0); q = case["init"][:, f].copy(); b = np.full(K, Cin)
    vox = pd.read_csv(hosts_csv).voxel.values; J = np.where(case["serine_task"] >= 0, case["serine_task"], 0.0); assert len(J) == len(vox)
    tv, tc = tvox(xml)
    if cells_override is not None: tc = np.full(len(tv), float(cells_override))
    for step in range(case["steps"]):
        c, b = T.advance(q / VOX, b, Cin); avail = c * VOX; nxt = avail.copy()
        if step >= start:
            C = avail[tv] / VOX; per = tc * GDW * dt / 60; u = per * LBSER * C / (KSER + C)
            res = np.where(avail[tv] > 0, np.minimum(1e-12, avail[tv] * .5), 0); u = np.minimum(u, np.maximum(0, avail[tv] - res))
            nxt[tv] -= u
        np.add.at(nxt, vox, J * .12 * dt / 60); q = nxt
    return avail, case
F41 = tvox(T2 / "inputs/fel_perf_r075/control.xml")[0]
def ser41(avail): return float(1e3 * avail[F41].mean() / VOX)
def engine_ser41(run, NF=25, SERF=6):
    n = json.load(open(run / "summary.json"))["accepted_steps"]; blk = 3 * N * NF * 8
    with gzip.open(run / "states.f64.gz") as fh: fh.seek((n - 1) * blk); x = np.frombuffer(fh.read(blk), "<f8").reshape(3, N, NF)[1, :, SERF]
    return float(1e3 * x[F41].mean() / VOX)
out = dict(validacao={}, previsao={}, teto_mmol_gDW_h=float(LBSER))
for tag, D, arm in (("T2", T2, "fel_perf_r075"), ("T2", T2, "fel_perf_r150"), ("T3", T3, "fel_pnh_r075"), ("T3", T3, "fel_pnh_r150")):
    a, _ = simulate(D / "inputs" / arm / "control.xml", D / "runs" / arm / "hosts.csv"); r, e = ser41(a), engine_ser41(D / "runs" / arm)
    out["validacao"][f"{tag}_{arm}"] = dict(replica=r, motor=e, rel=r / e - 1); print("valida", tag, arm, f"replica {r:.4f} motor {e:.4f} rel {r/e-1:+.2e}")
for new, D, arm, n in (("fel_pnh2_r075", T3, "fel_pnh_r075", 2), ("fel_pnh2_r150", T3, "fel_pnh_r150", 2),
                       ("fel_perf4_r075", T2, "fel_perf_r075", 4), ("fel_perf4_r150", T2, "fel_perf_r150", 4)):
    a, _ = simulate(D / "inputs" / arm / "control.xml", D / "runs" / arm / "hosts.csv", cells_override=n); out["previsao"][new] = ser41(a); print("preve", new, f"{ser41(a):.4f}")
json.dump(out, open(HERE / "PREFLIGHT_T4.json", "w"), indent=1)
