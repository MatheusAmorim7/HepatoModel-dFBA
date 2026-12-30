#!/usr/bin/env python3
"""Score protocol HC (HC0-HC7 of PROTOCOL_HC.md). Writes SCORES_HC.json. Reads sealed folders only (no bytecode written there)."""
import gzip, hashlib, json, re, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent; NB = HERE.parent; ROOT = NB.parent
PRJ = ROOT / "sample_projects_intracellular/fba/hepatic_lobule_dfba"
sys.path.insert(0, str(PRJ / "scripts")); from common import reaction_ids, cells_info
RX = reaction_ids(); NR = len(RX); _, VOXH, SEG_H, SEG_V = cells_info(); VOXH, SEG_H, SEG_V = map(np.asarray, (VOXH, SEG_H, SEG_V))
N, K, SEG, VOX = 2500, 48, 8, .008
HB = NB / "lobule_hb_flow_correction_2026_12_09"; H = NB / "lobule_zonation_per_enzyme_2026_12_03"
META = json.load(open(HERE / "inputs/arms.json")); ARMS = [a for a in META if not a.startswith("PAR")]
J = {"r0123": 1.482, "r0487": 0.856, "r0396": 2.0232727272727}; GP_UB = 0.116727272727273
x = (SEG_H + .5) / 8
def m(s): E = 1 + (1 / s - 1) * x; return E / E.mean()
def fields(xml):
    s = Path(xml).read_text(); i = s.find("<finite_resource_control"); j = s.find("<capacity_maps", i)
    return re.findall(r'<field name="([^"]+)"', s[i:j])

def block(path, size, steps):
    """Return the requested 1-based steps of a gz stream of fixed-size blocks."""
    out = {}; f = gzip.open(path)
    for k in range(1, max(steps) + 1):
        b = f.read(size)
        if k in steps: out[k] = b
    return out

def metrics(a):
    d = HERE / "runs" / a; xml = HERE / "inputs" / a / "control.xml"
    if (d / "rejection.json").exists():
        r = json.load(open(d / "rejection.json")); F = fields(xml); out = dict(status="rejected", kind=r.get("kind"), voxel=r.get("failed_voxel"), commits=r.get("commits"))
        p = d / "rejected_available.f64"
        if p.exists():
            av = np.fromfile(p).reshape(N, len(F)); occ = np.unique(VOXH); v = r.get("failed_voxel")
            out["failed_voxel_over_median"] = {f: float(av[v, F.index(f)] / np.median(av[occ, F.index(f)])) for f in ("oxygen", "ammonia", "glycerol", "lactate", "alanine") if np.median(av[occ, F.index(f)]) > 0}
        return out
    if not (d / "summary.json").exists(): return dict(status="not_executed")
    n = json.load(open(d / "summary.json"))["accepted_steps"]; F = fields(xml)
    fl = {k: np.frombuffer(b, "<f8").reshape(3000, NR) for k, b in block(d / "fluxes.f64.gz", 3000 * NR * 8, {300, n}).items()}
    st = np.frombuffer(block(d / "states.f64.gz", 3 * N * len(F) * 8, {n})[n], "<f8").reshape(3, N, len(F))
    L = fl[n]; c = lambda r, f=L: f[:, RX.index(r)]
    seg = lambda r: np.array([c(r)[SEG_H == k].mean() for k in range(SEG)])
    s = META[a]["s"]; kap = META[a]["kappa"]
    cap = {r: kap * m(s[q]) * J[r] for r, q in (("r0123", "PEPCK"), ("r0487", "FBP1"), ("r0396", "G6Pase"))}
    over = lambda r, capv: [round(float((c(r) / capv)[SEG_H == k].mean()), 4) for k in range(SEG)]
    o2 = st[1][:, F.index("oxygen")] / VOX; occ = np.unique(VOXH)
    org = {r: float(c(r).mean()) for r in ("EX_HC00040_s", "EX_HC00177_s", "EX_HC00017_s", "EX_HC00114_s", "EX_HC00048_s", "GLYCOGEN_SUPPLY", "r0123", "r0487", "r0396")}
    drift = {r: float(abs(c(r).mean() / c(r, fl[300]).mean() - 1)) for r in ("EX_HC00040_s", "EX_HC00177_s", "EX_HC00017_s")}
    return dict(status="accepted", steps=n, glucose_per_host=org["EX_HC00040_s"], lactate_per_host=org["EX_HC00177_s"], oxygen_per_host=org["EX_HC00017_s"],
                glycerol_per_host=org["EX_HC00114_s"], alanine_per_host=org["EX_HC00048_s"],
                PEPCK_ratio=float(seg("r0123")[0] / seg("r0123")[7]), FBP1_ratio=float(seg("r0487")[0] / seg("r0487")[7]), G6Pase_ratio=float(seg("r0396")[0] / seg("r0396")[7]),
                glucose_ratio=float(seg("EX_HC00040_s")[0] / seg("EX_HC00040_s")[7]),
                PEPCK_by_segment=[round(float(v), 4) for v in seg("r0123")], glucose_by_segment=[round(float(v), 4) for v in seg("EX_HC00040_s")],
                PEPCK_over_cap=over("r0123", cap["r0123"]), FBP1_over_cap=over("r0487", cap["r0487"]), G6Pase_over_cap=over("r0396", cap["r0396"]),
                glycogen_over_cap=over("GLYCOGEN_SUPPLY", GP_UB * m(s["GP"])),
                O2_tissue_PC_PP=float(o2[occ][SEG_V[occ] == 7].mean() / o2[occ][SEG_V[occ] == 0].mean()),
                drift_300_400=drift, ledger_max_pmol=float(pd.read_csv(d / "ledger.csv").ledger_error_pmol.abs().max()))

R = {a: metrics(a) for a in ARMS}; S = {"results": R}
ok = lambda *a: all(R[x]["status"] == "accepted" for x in a)
pct = lambda a, b: 100 * (R[a]["glucose_per_host"] / R[b]["glucose_per_host"] - 1)
# HC0 parity
NF = len(fields(HERE / "inputs/PAR20_base/control.xml")); par = {}
for fn, blk in (("states.f64.gz", 3 * N * NF * 8), ("fluxes.f64.gz", 3000 * NR * 8), ("vessel.f64.gz", NF * K * 8)):
    p = HERE / "runs/PAR20_base" / fn
    if not p.exists(): par[fn] = "missing"; continue
    a = gzip.open(p).read(); b = gzip.open(HB / "runs/FEL_U021_hb" / fn).read(20 * blk); par[fn] = (len(a) == 20 * blk) and a == b
S["HC0"] = dict(detail=par, passes=all(v is True for v in par.values()))
S["HC1"] = dict(detail={a: (r["status"], r.get("steps") or r.get("commits"), r.get("ledger_max_pmol")) for a, r in R.items()},
                passes=all(r["status"] == "accepted" and r["steps"] == 400 and r["ledger_max_pmol"] <= 1e-9 for r in R.values()))
if ok(*ARMS):
    h2 = {f"{a}_vs_C3_s3_k15_pct": pct(a, "C3_s3_k15") for a in ("H1_central_k15", "H2_menosDP_k15", "H3_maisDP_k15", "C0_uniform_k15")}
    h2["H4_central_k10_vs_C3_s3_k10_pct"] = pct("H4_central_k10", "C3_s3_k10")
    S["HC2"] = dict(detail=h2, passes=all(abs(v) <= 1 for v in h2.values()))
    band = dict(C0_uniform_k15=(0.8, 1.3), C3_s3_k15=(1.9, 3.2), H1_central_k15=(2.0, 3.3), H2_menosDP_k15=(1.1, 1.9), H3_maisDP_k15=(2.7, 4.6))
    rr = {a: R[a]["PEPCK_ratio"] for a in band}
    S["HC3"] = dict(detail={a: (round(rr[a], 3), band[a], band[a][0] <= rr[a] <= band[a][1]) for a in band},
                    order_H2_H1_H3=rr["H2_menosDP_k15"] < rr["H1_central_k15"] < rr["H3_maisDP_k15"],
                    passes=all(band[a][0] <= rr[a] <= band[a][1] for a in band) and rr["H2_menosDP_k15"] < rr["H1_central_k15"] < rr["H3_maisDP_k15"])
    g15, g10 = R["C3_s3_k15"]["glucose_per_host"], R["C3_s3_k10"]["glucose_per_host"]
    S["HC4"] = dict(detail=dict(C3_s3_k15=g15, C3_s3_k10=g10), passes=2.2 <= g15 <= 2.7 and 1.9 <= g10 <= 2.3)
    S["HC5"] = dict(detail={a: min(R[a]["glycogen_over_cap"]) for a in ARMS}, passes=all(min(R[a]["glycogen_over_cap"]) >= 0.99 for a in ARMS))
    S["HC6"] = dict(detail={a: max(R[a]["drift_300_400"].values()) for a in ARMS}, passes=all(max(R[a]["drift_300_400"].values()) < 0.01 for a in ARMS))
else:
    for k in ("HC2", "HC3", "HC4", "HC5", "HC6"): S[k] = dict(passes=False, note="not scorable: some arm not accepted")
# HC7 sealed folders and base input
snap = json.load(open(HERE / "sealed_mtimes.json")); changed = []
for p, (mt, sz) in snap.items():
    q = ROOT / p
    if not q.exists() or q.stat().st_mtime_ns != mt or q.stat().st_size != sz: changed.append(p)
base_sha = hashlib.sha256((HB / "inputs/FEL_U021_hb/control.xml").read_bytes()).hexdigest()
prot = json.load(open(HERE / "protocol.json"))["protected"]
prot_changed = [k for k, v in prot.items() if hashlib.sha256((ROOT / k).read_bytes()).hexdigest() != v]
S["HC7"] = dict(sealed_files=len(snap), changed=changed[:20], protected_changed=prot_changed, passes=not changed and not prot_changed)
# reference values of protocol H (ATPM 5) for the comparison table
SH = json.load(open(H / "SCORES_H.json")); S["H_reference_atpm5"] = {a: dict(glucose_per_host=v.get("glucose_per_host"), PEPCK_ratio=v.get("PEPCK_ratio"))
                                                                        for a, v in SH.items() if isinstance(v, dict) and "PEPCK_ratio" in v}
keys = [f"HC{i}" for i in range(8)]; S["score"] = f"{sum(bool(S[k]['passes']) for k in keys)}/8"
(HERE / "SCORES_HC.json").write_text(json.dumps(S, indent=1)); print(S["score"], json.dumps({k: S[k].get("passes") for k in keys}))
