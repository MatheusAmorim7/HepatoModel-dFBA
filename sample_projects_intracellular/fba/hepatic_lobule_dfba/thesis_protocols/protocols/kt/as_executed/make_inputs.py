#!/usr/bin/env python3
"""Inputs do protocolo KT (PROTOCOL_KT.md). Base: control.xml do braco TS L_off, como em ZU/DS/NH.
Diferencas em relacao ao ZU: (1) o atributo serine_task e REMOVIDO de todos os 3000 perfis, para que
a troca de serina nao seja fixada no setup; (2) o campo serina passa a uptake="true"; (3) entra o bloco
<kinetic_exchange>, lido pelo motor native_kt a cada passo."""
import hashlib, json, sys
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); from scenarios9 import *
SRC = NB / "lobule_tumor_sink_nitrogen_scenarios_2026_12_07/inputs/L_off/control.xml"
PRE = json.load(open(HERE / "PREFLIGHT_ARMS.json"))["arms"]
IN_RING = np.zeros(3000, bool); IN_RING[np.array(RING)] = True
out = {}
for name, v in ARMS.items():
    tree = ET.parse(SRC); root = tree.getroot(); fc = root.find("finite_resource_control")
    fc.set("output", str(HERE / "runs")); root.find("save/folder").text = str(HERE / "runs")
    c = fc.find("case"); c.set("label", name); c.set("steps", "400")
    ts = fc.find("tumor_sink"); assert ts is not None; ts.set("Km_mM", repr(TUMOR["Km_mM"]))
    # entrada de serina do braco
    vas = fc.find("vascular"); inl = [i for i in vas.findall("inlet") if i.get("field") == "serine"]; assert len(inl) == 1
    if v["Cin"] > 0: inl[0].set("mM", repr(float(v["Cin"])))
    else: vas.remove(inl[0])
    # o campo serina precisa permitir captacao: a lei cinetica impoe J<0 quando P*C > E
    sf = [f for f in fc.findall("field") if f.get("name") == "serine"]; assert len(sf) == 1
    assert sf[0].get("uptake") == "false"; sf[0].set("uptake", "true")
    # fator de nitrogenio igual em todos os bracos: isola E de g
    for old in fc.findall("bound_scales"): fc.remove(old)
    bs = ET.SubElement(fc, "bound_scales")
    for r in NIN: ET.SubElement(bs, "scale", reaction=r, lower=repr(float(v["g"])), upper="1.0")
    for r in NOUT: ET.SubElement(bs, "scale", reaction=r, lower="1.0", upper=repr(float(v["g"])))
    # ureia uniforme; serine_task REMOVIDO (senao o setup fixaria lower=upper e mataria a lei cinetica)
    n_rm = 0
    for i, p in enumerate(fc.find("capacity_maps")):
        assert int(p.get("cell_id")) == i
        p.set("urea_task", repr(float(v["urea"])))
        if "serine_task" in p.attrib: del p.attrib["serine_task"]; n_rm += 1
    assert "serine_task" not in ET.tostring(fc.find("capacity_maps")).decode()
    # lei cinetica: E no anel induzido, 0 fora; P igual para os 3000
    ke = ET.SubElement(fc, "kinetic_exchange", field="serine", E_default="0.0", P_default=repr(float(v["P"])))
    n_h = 0
    if v["E"] > 0:
        for cid in sorted(RING): ET.SubElement(ke, "host", id=str(int(cid)), E=repr(float(v["E"])), P=repr(float(v["P"]))); n_h += 1
    # o nitrogenio tem de bancar a exportacao MAXIMA (C=0 => J=E) no host de maior ureia
    assert 0.4315 * v["g"] - 2 * v["urea"] >= v["E"] - 1e-9, (name, 0.4315 * v["g"] - 2 * v["urea"], v["E"])
    d = HERE / "inputs" / name; d.mkdir(parents=True, exist_ok=True)
    tree.write(d / "control.xml", encoding="utf-8", xml_declaration=True)
    out[name] = dict({k: val for k, val in v.items() if k != "rotulo"}, rotulo=v["rotulo"], n_ring_hosts=n_h,
        serine_task_removidos=n_rm, s_max_host=0.4315 * v["g"] - 2 * v["urea"], steps=400, Km_mM=TUMOR["Km_mM"],
        previsao_foco_uM=PRE[name]["foco_uM"], previsao_tumor_pmol_h=PRE[name]["tumor_pmol_h"],
        previsao_cruza_K=PRE[name]["cruza_K"], previsao_J_lobulo=PRE[name]["J_lobulo"],
        sha256=hashlib.sha256((d / "control.xml").read_bytes()).hexdigest())
    print("%-7s Cin=%.4f E=%.4f g=%.4f P=%.5f | anel %4d | previsao foco %7.3f uM cruza=%s" % (
        name, v["Cin"], v["E"], v["g"], v["P"], n_h, PRE[name]["foco_uM"], PRE[name]["cruza_K"]))
(HERE / "inputs/arms.json").write_text(json.dumps(out, indent=1))
