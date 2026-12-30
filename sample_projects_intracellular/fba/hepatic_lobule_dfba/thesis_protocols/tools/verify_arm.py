#!/usr/bin/env python3
"""Compare a run of yours with the reference that ships in the package (ledger.csv, kinetic.csv, rejection.json).
usage: tools/verify_arm.py <protocol> <arm> [--work DIR] [--tol 1e-9] [--strict]
Compares the first n steps both runs have (so a --steps N smoke test is checked against the same prefix of the full reference).
Default (portable): physical columns must agree within --tol relative (like `make quick` of this project, 1e-9); the two mass-balance
certificate columns (ledger_error_pmol, transport_residual_pmol) are floating-point noise of order 1e-13, so they are only required to stay <= 1e-9.
--strict: every column must agree to 1e-12 and rejection.json in every field (expected only on the same CPU/compiler as the reference;
-march=native can change the last bits elsewhere).
Rejections: if your run was rejected, the reference must have been rejected after the same number of accepted steps ("commits"), with the same kind
and failed voxel. If your run stopped earlier on purpose (--steps N) and the reference was rejected later, only the prefix is compared.
Exit 0 = reproduced, 1 = differs."""
import argparse, gzip, io, json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); import materialize as M
CERT = {"ledger_error_pmol", "transport_residual_pmol"}

def rel(a, b): return np.abs(a - b) / np.maximum(np.maximum(np.abs(a), np.abs(b)), 1e-300)

def cmp(ref, new, tol, strict, name):
    n = min(len(ref), len(new)); ref, new = ref.iloc[:n].reset_index(drop=True), new.iloc[:n].reset_index(drop=True); worst, bad = 0.0, []
    for c in ref.columns:
        if c not in new.columns: bad.append(f"{c}: missing"); continue
        if not np.issubdtype(ref[c].dtype, np.number):
            if not (ref[c].astype(str) == new[c].astype(str)).all(): bad.append(f"{c}: text differs")
            continue
        a, b = ref[c].to_numpy(float), new[c].to_numpy(float)
        if c in CERT and not strict: m = float(max(np.abs(a).max(), np.abs(b).max())) if n else 0.0; ok = m <= 1e-9   # certificate: only its size matters
        else: m = float(rel(a, b).max()) if n else 0.0; ok = m <= (1e-12 if strict else tol); worst = max(worst, m)
        if not ok: bad.append(f"{c}: max {m:.3e}")
    print(f"  {name}: {n} steps/rows compared, worst physical relative difference {worst:.2e}", "OK" if not bad else "DIFFERS " + "; ".join(bad[:6]))
    return not bad

def load(p): return json.load(open(p)) if p.exists() else None

ap = argparse.ArgumentParser(); ap.add_argument("protocol"); ap.add_argument("arm"); ap.add_argument("--work", default=str(M.PKG / "work"))
ap.add_argument("--tol", type=float, default=1e-9); ap.add_argument("--strict", action="store_true"); a = ap.parse_args()
ref = M.PKG / "protocols" / a.protocol / "reference" / a.arm; run = Path(a.work).resolve() / a.protocol / "out" / a.arm; ok = True
print(f"verify {a.protocol}/{a.arm}: {run}  vs  reference ({'strict' if a.strict else f'tol {a.tol:g}'})")
rj, rn, sm = load(ref / "rejection.json"), load(run / "rejection.json"), load(run / "summary.json")
if rn is None and sm is None: print("  your run has neither summary.json nor rejection.json (still running, or it crashed: see <arm>_stderr.txt)"); ok = False
if rn is not None:
    if rj is None: print(f"  your run was rejected after {rn.get('commits')} accepted steps, the reference was not rejected"); ok = False
    else:
        keys = sorted(set(rj) | set(rn)) if a.strict else ["kind", "commits", "failed_voxel"]; d = {k: (rj.get(k), rn.get(k)) for k in keys if rj.get(k) != rn.get(k)}
        print(f"  rejection: reference after {rj.get('commits')} accepted steps, yours after {rn.get('commits')}:", "OK" if not d else f"DIFFERS (reference, yours) {d}"); ok &= not d
elif rj is not None and sm is not None:
    if rj["commits"] < sm["accepted_steps"]: print(f"  the reference was rejected after {rj['commits']} accepted steps, but your run accepted {sm['accepted_steps']}: DIFFERS"); ok = False
    else: print(f"  the reference was rejected later (after {rj['commits']} accepted steps); your run stopped at {sm['accepted_steps']} (--steps), so only that prefix is compared")
if (ref / "ledger.csv.gz").exists() and (run / "ledger.csv").exists():
    L = pd.read_csv(run / "ledger.csv"); n_user = rn["commits"] if rn else sm["accepted_steps"] if sm else None
    if n_user is not None and len(L) != 25 * n_user: print(f"  ledger.csv has {len(L)} rows, expected 25 x {n_user}: DIFFERS"); ok = False
    ok &= cmp(pd.read_csv(io.BytesIO(gzip.decompress((ref / "ledger.csv.gz").read_bytes()))), L, a.tol, a.strict, "ledger.csv")
elif (ref / "ledger.csv.gz").exists(): print("  no ledger.csv in your run (did it finish?)"); ok = False
if (ref / "kinetic.csv").exists() and (run / "kinetic.csv").exists(): ok &= cmp(pd.read_csv(ref / "kinetic.csv"), pd.read_csv(run / "kinetic.csv"), a.tol, a.strict, "kinetic.csv")
if (ref / "serine_realized.csv").exists() and (run / "serine_realized.csv").exists(): ok &= cmp(pd.read_csv(ref / "serine_realized.csv"), pd.read_csv(run / "serine_realized.csv"), a.tol, a.strict, "serine_realized.csv")
if (ref / "tumor_growth.csv").exists() and (run / "tumor_growth.csv").exists(): ok &= cmp(pd.read_csv(ref / "tumor_growth.csv"), pd.read_csv(run / "tumor_growth.csv"), a.tol, a.strict, "tumor_growth.csv")
print("REPRODUCED" if ok else "DIFFERS"); sys.exit(0 if ok else 1)
