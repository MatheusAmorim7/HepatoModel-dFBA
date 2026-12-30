#!/usr/bin/env python3
"""Headline numbers of protocol AQ (aqueous fraction of the voxel), recomputed from your run and printed next to SCORES_AQ.json.
usage: tools/aq_headline.py <arm> [--work DIR] [--tol 1e-9]        (protocol is always `aq`; arms: aq050_perf2 aq050_pnh2 aq020_perf2 aq020_pnh2)

Why this tool exists: `focus_serine.py` averages over ALL voxels of the arm's focus (178 at 150 um), but the number registered in SCORES_AQ.json,
`serina41_uM`, is the mean over the 41-voxel core, the focus voxels of `t2/fel_perf_r075` (the same 41 voxels the T5 headline uses), so that the
fraction-1.0 reference of the sealed T5 run is comparable. Concentration = amount / (0.008 nL x aqueous_fraction): the whole point of AQ is that the divisor
changes, with the fraction read from <finite_resource_control aqueous_fraction="..."> of the arm's own control.xml.
Reads the last accepted step of states.f64.gz (gzip, sequential: ~30 s). Exit 0 if serina41_uM agrees with SCORES_AQ.json within --tol (relative), else 1."""
import argparse, gzip, json, re, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); import materialize as M; from replica import read_case, VOX, N

ap = argparse.ArgumentParser(); ap.add_argument("arm"); ap.add_argument("--work", default=str(M.PKG / "work")); ap.add_argument("--tol", type=float, default=1e-9); a = ap.parse_args()
run = Path(a.work).resolve() / "aq" / "out" / a.arm; ctl = Path(a.work).resolve() / "aq" / "inputs" / a.arm / "control.xml"
txt = ctl.read_text()


def focus_voxels(xml):
    m = re.search(r"<tumor_network [^>]*>(.*?)</tumor_network>", xml, re.S); assert m, "this arm has no tumour focus"
    return [int(v) for v in re.findall(r'<voxel id="(\d+)"', m.group(1))]


tv = focus_voxels(txt)
core = focus_voxels(gzip.decompress((M.PKG / "protocols" / "t2" / "inputs" / "fel_perf_r075" / "control.xml.gz").read_bytes()).decode())
assert len(core) == 41, f"expected the 41-voxel core of t2/fel_perf_r075, got {len(core)}"
phi = float(re.search(r'aqueous_fraction="([^"]+)"', txt).group(1)) if 'aqueous_fraction="' in txt else 1.0
F = read_case(ctl)["fields"]; NF = len(F); fo, fs = F.index("oxygen"), F.index("serine"); BLK = 3 * N * NF * 8
n = json.load(open(run / "summary.json"))["accepted_steps"]
with gzip.open(run / "states.f64.gz") as f: f.seek((n - 1) * BLK); b = np.frombuffer(f.read(BLK), "<f8").reshape(3, N, NF)[1]
v = VOX * phi
got = dict(serina41_uM=float(1e3 * b[core, fs].mean() / v), O2_media_uM=float(1e3 * b[tv, fo].mean() / v), O2_foco_pmol=float(b[tv, fo].sum()))
print(f"aq/{a.arm}: {n} steps, aqueous fraction {phi:g}, {len(tv)} focus voxels, {len(core)}-voxel core")
ref = json.load(open(M.PKG / "protocols" / "aq" / "SCORES_AQ.json"))["bracos"].get(a.arm); ok = True
for k, x in got.items():
    r = ref.get(k) if ref else None
    if r is None: print(f"  {k:15s} {x:.10g}   (no reference in SCORES_AQ.json)"); continue
    d = x / r - 1; flag = "OK" if abs(d) <= a.tol else "DIFFERS"; ok &= abs(d) <= a.tol if k == "serina41_uM" else True
    print(f"  {k:15s} {x:.10g}   SCORES_AQ.json {r:.10g}   relative difference {d:+.2e}  {flag}")
print("HEADLINE REPRODUCED (serina41_uM)" if ok else "HEADLINE DIFFERS"); sys.exit(0 if ok else 1)
