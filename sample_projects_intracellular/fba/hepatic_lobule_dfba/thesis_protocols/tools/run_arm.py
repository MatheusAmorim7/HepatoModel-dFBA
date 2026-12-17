#!/usr/bin/env python3
"""Build (if needed), materialise and run one arm with the single engine t3 (it reproduces every protocol, also those first run with ts2/kt/hb/t2: verification/).
usage: tools/run_arm.py <protocol> <arm> [--steps N] [--work DIR] [--engine PATH]
One full arm takes 30-60 min on one core and writes about 1.2 GB (states/fluxes are gzip raw binaries). --steps N runs only the first N steps
(copy of the input; use it for smoke tests). The engine is single-threaded, so two arms can run in parallel on two cores.
Exit code 42 = the engine rejected a step (atomic transaction, nothing is repaired): see <outdir>/rejection.json, which is a result, not a crash."""
import argparse, os, subprocess, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent)); import materialize as M

ap = argparse.ArgumentParser(); ap.add_argument("protocol"); ap.add_argument("arm"); ap.add_argument("--steps", type=int); ap.add_argument("--work", default=str(M.PKG / "work")); ap.add_argument("--engine", help="use this binary instead of build/native_<engine>")
a = ap.parse_args(); r = M.materialize(a.protocol, a.arm, a.work, a.steps); eng = Path(a.engine).resolve() if a.engine else M.PKG / "build" / f"native_{r['engine']}"
if not eng.exists(): subprocess.check_call(["bash", str(M.PKG / "engine" / "build_engine.sh"), r["engine"]])
env = dict(os.environ, ATPM_EXPECTED="21.6"); log = Path(a.work).resolve() / a.protocol / "out"
t0 = time.time(); print(f"running {a.protocol}/{a.arm} with {eng.name} ({a.steps or 'all'} steps) ...", flush=True)
with open(log / f"{a.arm}_stdout.txt", "w") as so, open(log / f"{a.arm}_stderr.txt", "w") as se:
    rc = subprocess.call([str(eng), str(r["control"]), r["label"], str(r["outdir"]), "replay", "warm", "gzip"], cwd=M.PRJ, env=env, stdout=so, stderr=se)
print(f"rc={rc}  {time.time() - t0:.0f} s  outdir={r['outdir']}")
if rc == 42: print("step rejected (see rejection.json) - reported, never repaired")
sys.exit(0 if rc in (0, 42) else rc)
