#!/usr/bin/env python3
"""Inputs do protocolo ZU (PROTOCOL_ZU.md). Base: control.xml do braco TS L_off."""
import hashlib, json, sys
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); from scenarios8 import *
SRC = NB / "lobule_tumor_sink_nitrogen_scenarios_2026_12_07/inputs/L_off/control.xml"; out = {}
for name, v in ARMS.items():
    hosts, q, g, t = set(v["hosts"]), v["task"], v["g"], v["tasks"]
    tree = ET.parse(SRC); root = tree.getroot(); fc = root.find("finite_resource_control")
    fc.set("output", str(HERE / "runs")); root.find("save/folder").text = str(HERE / "runs")
    c = fc.find("case"); c.set("label", name); c.set("steps", "400")
    ts = fc.find("tumor_sink"); assert ts is not None; ts.set("Km_mM", repr(TUMOR["Km_mM"]))
    vas = fc.find("vascular"); inl = [i for i in vas.findall("inlet") if i.get("field") == "serine"]
    assert len(inl) == 1; vas.remove(inl[0])
    for old in fc.findall("bound_scales"): fc.remove(old)
    bs = ET.SubElement(fc, "bound_scales")
    for r in NIN: ET.SubElement(bs, "scale", reaction=r, lower=repr(float(g)), upper="1.0")
    for r in NOUT: ET.SubElement(bs, "scale", reaction=r, lower="1.0", upper=repr(float(g)))
    n_set = 0
    for i, p in enumerate(fc.find("capacity_maps")):
        assert int(p.get("cell_id")) == i
        p.set("urea_task", repr(float(t[i]))); p.set("serine_task", repr(q) if i in hosts else "0.0")
        n_set += i in hosts
    assert n_set == len(hosts), (name, n_set, len(hosts))
    # o g deve viabilizar o hepatocito de MAIOR ureia com a tarefa de serina pedida
    assert 0.4315 * g - 2 * t.max() >= (q - 1e-9), (name, 0.4315 * g - 2 * t.max(), q)
    assert abs(t.mean() - v["U_mean"]) < 1e-9, (name, t.mean())
    d = HERE / "inputs" / name; d.mkdir(parents=True, exist_ok=True)
    tree.write(d / "control.xml", encoding="utf-8", xml_declaration=True)
    out[name] = dict(gene=v["gene"], U_mean=v["U_mean"], g=g, task=q, export=v["export"], n_hosts=len(hosts),
                     urea_min=float(t.min()), urea_max=float(t.max()), urea_ring_mean=float(t[RING].mean()),
                     urea_lobule_total=float(t.sum()), s_max_at_max_urea=0.4315 * g - 2 * float(t.max()),
                     total_unit_hosts=len(hosts) * q, N_uptake_units=0.4315 * g, inlet_serine_mM=0.0,
                     Km_mM=TUMOR["Km_mM"], steps=400, sha256=hashlib.sha256((d / "control.xml").read_bytes()).hexdigest())
(HERE / "inputs/arms.json").write_text(json.dumps(out, indent=1))
for k, v in out.items():
    print("%-9s %-5s g=%.3f U=%.3f-%.3f anel=%.3f total=%.1f  %4d hosts" % (
        k, v["gene"], v["g"], v["urea_min"], v["urea_max"], v["urea_ring_mean"], v["urea_lobule_total"], v["n_hosts"]))
