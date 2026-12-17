#!/usr/bin/env python3
"""Replica offline do transporte de UM campo (vascular.h SerialTransport) + sumidouro tumoral +
troca hepatocitaria FIXADA por host (tarefa ou lei cinetica). Com a troca de serina fixada por
fora do LP, a dinamica do campo serina nao depende do LP (exceto por rejeicao). Serve para
pre-voo e calibracao; validada contra corridas do motor antes de ser usada (ver validate_replica.py)."""
import numpy as np, xml.etree.ElementTree as ET
import scipy.sparse as sp, scipy.sparse.linalg as spl
N, NX, K, SEG, SECT, VOX = 2500, 50, 48, 8, 6, .008

def read_case(xml_path):
    r = ET.parse(xml_path).getroot().find("finite_resource_control")
    vc = r.find("vascular"); case = r.find("case")
    g = lambda a, d=None: float(case.get(a, vc.get(a, d)))
    node_map = np.array([int(float(x)) for x in vc.find("node_map").text.split()])
    inlets = {i.get("field"): float(i.get("mM")) for i in vc.findall("inlet")}
    fields = [f.get("name") for f in r.findall("field")]
    ts = r.find("tumor_sink"); tumor = None
    if ts is not None:
        tumor = dict(field=ts.get("field"), qmax=float(ts.get("qmax_pmol_h_per_cell")), Km=float(ts.get("Km_mM")),
                     voxels={int(v.get("id")): float(v.get("cells")) for v in ts.findall("voxel")})
    st = r.find("initial_stocks")
    init = np.array([[float(x) for x in v.text.split()] for v in st.findall("voxel")])
    prof = r.find("capacity_maps").findall("profile")
    stask = np.array([float(p.get("serine_task", -1)) for p in prof])
    return dict(ge=float(vc.get("ge")), gw=g("gw"), plasma=g("plasma_flow_nL_min"), Vb=g("blood_volume_nL"),
                dt=float(case.get("dt")), steps=int(case.get("steps")), LBP=int(case.get("local_pool", 0)),
                node_map=node_map, inlets=inlets, fields=fields, tumor=tumor, init=init, serine_task=stask)

class Transport:
    def __init__(s, dt, ge, gw, plasma, Vb, node_map):
        s.dt, s.gw, s.Fs, s.V, s.nm = dt, gw, plasma / SECT, Vb / K, node_map
        m = np.bincount(node_map, minlength=K); s.m = m
        rows, cols, vals = [], [], []
        def add(i, j, v): rows.append(i); cols.append(j); vals.append(v)
        deg = np.zeros(N)
        for y in range(NX):
            for x in range(NX):
                i = x + NX * y
                for j in ([i + 1] if x < NX - 1 else []) + ([i + NX] if y < NX - 1 else []):
                    add(i, j, -ge); add(j, i, -ge); deg[i] += ge; deg[j] += ge
        for i in range(N):
            add(i, i, VOX / dt + gw + deg[i]); add(i, N + node_map[i], -gw); add(N + node_map[i], i, -gw)
        for k in range(K):
            add(N + k, N + k, s.V / dt + s.Fs + gw * m[k])
            if k % SEG: add(N + k, N + k - 1, -s.Fs)
        s.lu = spl.splu(sp.csc_matrix((vals, (rows, cols)), shape=(N + K, N + K)))
    def advance(s, c_old, b_old, Cin):
        r = np.concatenate([VOX / s.dt * c_old, s.V / s.dt * b_old])
        r[N + np.arange(0, K, SEG)] += s.Fs * Cin
        x = s.lu.solve(r); return x[:N], x[N:]
    def outflow(s, b): return s.Fs * b[SEG - 1::SEG].sum()   # nL/min * mM = pmol/min

def simulate(case, vox, J_of_C, field="serine", steps=None, record=False):
    """J_of_C(C_host mM, step) -> troca por host em unidades de fluxo (>0 exporta). vox: voxel de cada host.
    Retorna (q final, b final, rec). rec["available"] = instantaneo pos-transporte do ultimo passo,
    que e o bloco 1 de states.f64 e a concentracao que o sumidouro tumoral enxerga."""
    f = case["fields"].index(field); dt = case["dt"]; steps = steps or case["steps"]
    T = Transport(dt, case["ge"], case["gw"], case["plasma"], case["Vb"], case["node_map"])
    Cin = case["inlets"].get(field, 0.0); q = case["init"][:, f].copy(); b = np.full(K, Cin)
    nm = case["node_map"]; mnode = np.bincount(nm, minlength=K)
    tv = np.array(sorted(case["tumor"]["voxels"])) if case["tumor"] and case["tumor"]["field"] == field else np.array([], int)
    tn = np.array([case["tumor"]["voxels"][v] for v in tv]) if len(tv) else np.array([])
    rec = dict(tumor_pmol=[], out_pmol_min=[], in_pmol_min=[], J_sum=[], deficit=[])
    avail_last = None
    for step in range(steps):
        c, bn = T.advance(q / VOX, b, Cin); avail = c * VOX; avail_last = avail
        nxt = avail.copy(); tu = 0.0
        if len(tv):
            C = avail[tv] / VOX; u = tn * case["tumor"]["qmax"] * C / (case["tumor"]["Km"] + C) * dt / 60
            nxt[tv] -= u; tu = u.sum()
        J = J_of_C(avail[vox] / VOX, step)
        np.add.at(nxt, vox, J * .12 * dt / 60)
        neg = nxt < 0; dfc = 0.0
        if neg.any():
            assert case["LBP"] == 1, "Negative_tissue_without_local_pool"
            d = np.bincount(nm[neg], weights=-nxt[neg], minlength=K); nxt[neg] = 0; dfc = d.sum()
            bn = (s_amt := (T.V * bn - d)) / T.V; assert (s_amt > -1e-12).all(); bn = np.maximum(bn, 0)
        q, b = nxt, bn
        rec["tumor_pmol"].append(tu); rec["out_pmol_min"].append(T.outflow(b)); rec["in_pmol_min"].append(T.Fs * SECT * Cin)
        rec["J_sum"].append(float(J.sum())); rec["deficit"].append(dfc)
    # q = estoque final do passo (bloco 2 de states.f64); avail = pos-transporte (bloco 1), o que o tumor ve
    return q, b, dict({k: np.array(v) for k, v in rec.items()}, available=avail_last)
