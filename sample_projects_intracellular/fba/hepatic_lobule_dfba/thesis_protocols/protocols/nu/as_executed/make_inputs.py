#!/usr/bin/env python3
"""Inputs do protocolo NU (PROTOCOL_NU.md): pares (g, ureia) x aneis, serina plasmatica zero.
Base: control.xml do braco TS L_off. O fator g escala os limites dos carregadores de N
(bound_scales, como no protocolo TS); a ureia e fixada por perfil; a serina do anel recebe s_max."""
import hashlib, json, sys
from pathlib import Path
import xml.etree.ElementTree as ET
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); from scenarios5 import *
SRC = NB / "lobule_tumor_sink_nitrogen_scenarios_2026_12_07/inputs/L_off/control.xml"; out = {}
for name, v in ARMS.items():
    hosts, q, g, U = set(v["hosts"]), v["task"], v["g"], v["U"]
    tree = ET.parse(SRC); root = tree.getroot(); fc = root.find("finite_resource_control")
    fc.set("output", str(HERE / "runs")); root.find("save/folder").text = str(HERE / "runs")
    c = fc.find("case"); c.set("label", name); c.set("steps", "400")
    ts = fc.find("tumor_sink"); assert ts is not None; ts.set("Km_mM", repr(TUMOR["Km_mM"]))
    vas = fc.find("vascular"); inl = [i for i in vas.findall("inlet") if i.get("field") == "serine"]
    assert len(inl) == 1; vas.remove(inl[0])                       # dieta sem serina
    for old in fc.findall("bound_scales"): fc.remove(old)
    bs = ET.SubElement(fc, "bound_scales")                          # aporte de N escalado por g
    for r in NIN: ET.SubElement(bs, "scale", reaction=r, lower=repr(g), upper="1.0")
    for r in NOUT: ET.SubElement(bs, "scale", reaction=r, lower="1.0", upper=repr(g))
    n_set = 0
    for i, p in enumerate(fc.find("capacity_maps")):
        assert int(p.get("cell_id")) == i
        p.set("urea_task", repr(U)); p.set("serine_task", repr(q) if i in hosts else "0.0")
        n_set += i in hosts
    assert n_set == len(hosts), (name, n_set, len(hosts))
    d = HERE / "inputs" / name; d.mkdir(parents=True, exist_ok=True)
    tree.write(d / "control.xml", encoding="utf-8", xml_declaration=True)
    out[name] = dict(pair=v["pair"], ring=v["ring"], g=g, urea_all_hosts=U, s_max=q, n_hosts=len(hosts),
                     total_unit_hosts=len(hosts) * q, inlet_serine_mM=0.0, Km_mM=TUMOR["Km_mM"], steps=400,
                     hosts=sorted(hosts), sha256=hashlib.sha256((d / "control.xml").read_bytes()).hexdigest())
(HERE / "inputs/arms.json").write_text(json.dumps(out, indent=1))
for k, v in out.items(): print("%-12s g=%.2f U=%.2f s_max=%.4f  %4d hosts  total %7.2f" % (k, v["g"], v["urea_all_hosts"], v["s_max"], v["n_hosts"], v["total_unit_hosts"]))
