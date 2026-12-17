#!/usr/bin/env python3
"""Valida replica.py contra corridas aceitas do motor: campo serina do tecido em todos os passos."""
import gzip, sys, json, numpy as np, pandas as pd
from pathlib import Path
from replica import read_case, simulate, N
NB = Path(__file__).resolve().parents[1]; NF = 25; SERF = 6
def check(folder, arm):
    D = NB / folder; case = read_case(D / "inputs" / arm / "control.xml")
    hosts = pd.read_csv(D / "runs" / arm / "hosts.csv"); vox = hosts.voxel.values
    J = np.where(case["serine_task"] >= 0, case["serine_task"], 0.0)
    q, b, rec = simulate(case, vox, lambda C, s: J)
    n = json.load(open(D / "runs" / arm / "summary.json"))["accepted_steps"]
    f = gzip.open(D / "runs" / arm / "states.f64.gz"); blk = 3 * N * NF * 8
    worst = 0.0; qs = []
    for s in range(n): qs.append(np.frombuffer(f.read(blk), "<f8").reshape(3, N, NF)[:, :, SERF])
    last = qs[-1]; d = [float(np.abs(last[i] - x).max()) for i, x in ((1, rec["available"]), (2, q))]
    t = pd.read_csv(D / "runs" / arm / "tumor.csv")
    tu = float(np.abs(t.uptake_pmol.values - rec["tumor_pmol"]).max()) if len(t) else None
    print(f"{folder[:28]:28s} {arm:10s} bloco1(pos-transp) e bloco2(estoque): " + " ".join(f"{x:.2e}" for x in d)
          + f" | escala {q.max():.3e} pmol | tumor max diff {tu:.2e} (escala {t.uptake_pmol.max():.2e})")
for folder, arm in [a.split(":") for a in sys.argv[1:]]: check(folder, arm)
