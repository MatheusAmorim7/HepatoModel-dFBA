#!/usr/bin/env python3
"""Inputs do protocolo AP (PROTOCOL_AP.md). Base: TS L_off, mesmo caminho do KT.
Diferenca em relacao ao KT: g e ureia vem do APORTE DE N MEDIDO, nao do que o motor sustenta."""
import hashlib, json, sys
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); from scenarios10 import *
SRC = NB / "lobule_tumor_sink_nitrogen_scenarios_2026_12_07/inputs/L_off/control.xml"
IN_RING = np.zeros(3000, bool); IN_RING[np.array(RING)] = True
out = {}
for name, v in ARMS.items():
    tree = ET.parse(SRC); root = tree.getroot(); fc = root.find("finite_resource_control")
    fc.set("output", str(HERE / "runs")); root.find("save/folder").text = str(HERE / "runs")
    c = fc.find("case"); c.set("label", name); c.set("steps", "400")
    fc.find("tumor_sink").set("Km_mM", repr(TUMOR["Km_mM"]))
    vas = fc.find("vascular"); inl = [i for i in vas.findall("inlet") if i.get("field") == "serine"]
    assert len(inl) == 1; vas.remove(inl[0])                      # dieta -SG
    sf = [f for f in fc.findall("field") if f.get("name") == "serine"]; assert len(sf) == 1
    assert sf[0].get("uptake") == "false"; sf[0].set("uptake", "true")
    for old in fc.findall("bound_scales"): fc.remove(old)
    bs = ET.SubElement(fc, "bound_scales")
    for r in NIN: ET.SubElement(bs, "scale", reaction=r, lower=repr(float(v["g"])), upper="1.0")
    for r in NOUT: ET.SubElement(bs, "scale", reaction=r, lower="1.0", upper=repr(float(v["g"])))
    t = v["tasks"]; n_rm = 0
    for i, p in enumerate(fc.find("capacity_maps")):
        assert int(p.get("cell_id")) == i
        p.set("urea_task", repr(float(t[i])))
        if "serine_task" in p.attrib: del p.attrib["serine_task"]; n_rm += 1
    assert "serine_task" not in ET.tostring(fc.find("capacity_maps")).decode()
    ke = ET.SubElement(fc, "kinetic_exchange", field="serine", E_default="0.0", P_default=repr(float(v["P"])))
    n_h = 0
    if v["E"] > 0:
        for cid in sorted(RING): ET.SubElement(ke, "host", id=str(int(cid)), E=repr(float(v["E"])), P=repr(float(v["P"]))); n_h += 1
    assert abs(t.mean() - v["U_mean"]) < 1e-12, (name, t.mean())   # total lobular preservado
    d = HERE / "inputs" / name; d.mkdir(parents=True, exist_ok=True)
    tree.write(d / "control.xml", encoding="utf-8", xml_declaration=True)
    out[name] = dict({k: val for k, val in v.items() if k != "tasks"}, n_ring_hosts=n_h, serine_task_removidos=n_rm,
        urea_min=float(t.min()), urea_max=float(t.max()), urea_lobule_total=float(t.sum()), steps=400,
        Km_mM=TUMOR["Km_mM"], sha256=hashlib.sha256((d / "control.xml").read_bytes()).hexdigest())
    print("%-15s g=%.4f U=%.2f-%.2f (%s) E=%.4f | anel %4d | s_max anel %+.4f | previsao %s" % (
        name, v["g"], t.min(), t.max(), v["gene"], v["E"], n_h, v["smax_anel_min"], v["previsao"]))
(HERE / "inputs/arms.json").write_text(json.dumps(out, indent=1, default=float))
