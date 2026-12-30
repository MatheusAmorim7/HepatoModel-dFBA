#!/usr/bin/env python3
"""Headline number of the tumour-focus protocols: mean serine (and O2) over the focus voxels at the last accepted step, in uM.
usage: tools/focus_serine.py <protocol> <arm> [--work DIR]
Reads the last step of states.f64.gz (the file is gzip, so it is read sequentially: ~30 s) and prints the value next to the one in the
protocol's SCORES*.json (field serina_foco_uM or serina_foco178_uM), when present. Only meaningful for arms with a <tumor_network> block.
The focus average always uses the arm's OWN focus voxels (numerator and denominator over the same population)."""
import argparse, gzip, json, re, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); import materialize as M; from replica import read_case, VOX, N

def find(o, key, arm):
    """first value of `key` found inside the sub-dict that is keyed by `arm`, anywhere in the SCORES json"""
    if isinstance(o, dict):
        if arm in o and isinstance(o[arm], dict) and key in o[arm]: return o[arm][key]
        for v in o.values():
            r = find(v, key, arm)
            if r is not None: return r
    return None

ap = argparse.ArgumentParser(); ap.add_argument("protocol"); ap.add_argument("arm"); ap.add_argument("--work", default=str(M.PKG / "work")); a = ap.parse_args()
run = Path(a.work).resolve() / a.protocol / "out" / a.arm; ctl = Path(a.work).resolve() / a.protocol / "inputs" / a.arm / "control.xml"
txt = ctl.read_text(); m = re.search(r"<tumor_network [^>]*>(.*?)</tumor_network>", txt, re.S); assert m, "this arm has no tumour focus"
m_phi = re.search(r'<finite_resource_control[^>]*\baqueous_fraction="([^"]+)"', txt)
phi = float(m_phi.group(1)) if m_phi else 1.0
vaq = VOX * phi
tv = [int(v) for v in re.findall(r'<voxel id="(\d+)"', m.group(1))]
F = read_case(ctl)["fields"]; NF = len(F); fo, fs = F.index("oxygen"), F.index("serine"); BLK = 3 * N * NF * 8
n = json.load(open(run / "summary.json"))["accepted_steps"]
with gzip.open(run / "states.f64.gz") as f: f.seek((n - 1) * BLK); b = np.frombuffer(f.read(BLK), "<f8").reshape(3, N, NF)[1]
ser, o2 = float(1e3 * b[tv, fs].mean() / vaq), float(1e3 * b[tv, fo].mean() / vaq)
print(f"{a.protocol}/{a.arm}: {n} steps, {len(tv)} focus voxels (phi={phi:g})  serine {ser:.4f} uM  O2 {o2:.3f} uM")
for js in sorted((M.PKG / "protocols" / a.protocol).glob("SCORES*.json")):
    ref = find(json.load(open(js)), "serina_foco_uM", a.arm)
    if ref is not None: print(f"  reference in {js.name}: serine {ref:.4f} uM   relative difference {ser / ref - 1:+.2e}")
