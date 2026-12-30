#!/usr/bin/env python3
"""Entradas T2 a partir dos control.xml do RH (felig_N788_hb, D98_Ec_hb; ja com o2_buffer_flow do HB). Edicoes por string, com assercoes:
- caminhos de saida (output= e <folder>) -> runs/ desta pasta;
- glicose plasmatica na entrada = 5,4 mM (Honka et al. 2025, J Endocr Soc, PMC12086998: mediana de jejum, 120 adultos);
- bracos tumorais: <tumor_sink> (Michaelis-Menten) substituido por <tumor_network> (MCF7, L1, lactato fixo, ligado no passo 200), steps=600;
- avascular: wall_off nos voxels do foco e hosts desses voxels NAO criados (geometria a priori autorizada em 2026-12-10), com
  cells.csv/profiles/frozen_inputs filtrados e renumerados, hosts= e occupied= no <case>.
Escreve inputs/<braco>/control.xml (+ cells.csv quando filtrado) e inputs/arms.json."""
import csv, json, re
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; NB = HERE.parent; ROOT = NB.parent
RH = NB / "lobule_hb_rerun_ds_il_nu_2026_12_09"
CELLS = ROOT / "sample_projects_intracellular/fba/hepatic_lobule_dfba/config/cells.csv"
GLC = 5.4; START = 200; STEPS = 600; LAC = 0.193742561180696
MAP = [("R_EX_o2_e", "oxygen"), ("R_EX_glc_e", "glucose"), ("R_EX_lac_L_e", "lactate"), ("R_EX_ser_L_e", "serine"), ("R_EX_gln_L_e", "glutamine"),
       ("R_EX_glu_L_e", "glutamate"), ("R_EX_nh4_e", "ammonia"), ("R_EX_ala_L_e", "alanine"), ("R_EX_asp_L_e", "aspartate"), ("R_EX_asn_L_e", "asparagine"),
       ("R_EX_tyr_L_e", "tyrosine"), ("R_EX_phe_L_e", "phenylalanine"), ("R_EX_gly_e", "glycine"), ("R_EX_arg_L_e", "arginine"), ("R_EX_orn_e", "ornithine"),
       ("R_EX_urea_e", "urea"), ("R_EX_co2_e", "CO2")]

def base(label):
    x = (RH / "inputs" / f"{label}_hb" / "control.xml").read_text()
    o_old = f'output="{RH / "runs"}"'; f_old = f'<folder>{RH / "runs"}</folder>'
    assert x.count(o_old) == 1 and x.count(f_old) == 1
    return x.replace(o_old, f'output="{HERE / "runs"}"').replace(f_old, f'<folder>{HERE / "runs"}</folder>')

def focus41(x):
    blk = re.search(r'<tumor_sink [^>]*>(.*?)</tumor_sink>', x, re.S); assert blk
    return sorted(int(v) for v in re.findall(r'<voxel id="(\d+)"', blk.group(1)))

def disk(center, r_vox):
    return sorted(v for v in range(2500) if (v % 50 - center[0]) ** 2 + (v // 50 - center[1]) ** 2 <= r_vox ** 2)

def set_case(x, **attrs):
    case = re.search(r'<case [^>]*/>', x).group(0); new = case
    for k, v in attrs.items():
        if f' {k}="' in new: new = re.sub(rf' {k}="[^"]*"', f' {k}="{v}"', new)
        else: new = new.replace(' />', f' {k}="{v}" />')
    assert x.count(case) == 1; return x.replace(case, new)

def add_glucose(x):
    assert '<inlet field="glucose"' not in x; a = '<inlet field="oxygen" mM="0.07868600494305554" />'; assert x.count(a) == 1
    return x.replace(a, a + f'<inlet field="glucose" mM="{GLC}" />')

def network(x, vox, cells, avascular):
    blk = re.search(r'<tumor_sink [^>]*>.*?</tumor_sink>', x, re.S).group(0)
    el = (f'<tumor_network file="{HERE / "mcf7_base.lp.txt"}" gDW_ng_per_cell="0.2" serine_Km_mM="0.0128" lactate_reaction="R_EX_lac_L_e" '
          f'lactate_fixed="{LAC!r}" start_step="{START}">' + "".join(f'<map reaction="{r}" field="{f}" />' for r, f in MAP)
          + "".join(f'<voxel id="{v}" cells="{cells}" />' for v in vox) + ("".join(f'<wall_off voxel="{v}" />' for v in vox) if avascular else "") + '</tumor_network>')
    return x.replace(blk, el)

def exclude_hosts(x, vox, outdir):
    fz = re.search(r'<frozen_inputs>(.*?)</frozen_inputs>', x, re.S); cells = re.findall(r'<cell id="(\d+)" voxel="(\d+)">', fz.group(1))
    assert [int(c) for c, _ in cells] == list(range(3000)); hv = np.array([int(v) for _, v in cells]); drop = set(np.where(np.isin(hv, vox))[0].tolist())
    keep = [i for i in range(3000) if i not in drop]; new_id = {old: k for k, old in enumerate(keep)}
    def fz_sub(m):
        i = int(m.group(1))
        return "" if i in drop else f'<cell id="{new_id[i]}" voxel="{m.group(2)}">{m.group(3)}</cell>'
    body = re.sub(r'<cell id="(\d+)" voxel="(\d+)">(.*?)</cell>', fz_sub, fz.group(1), flags=re.S)
    x = x.replace(fz.group(1), body)
    pm = re.search(r'<capacity_maps>(.*?)</capacity_maps>', x, re.S)
    def pr_sub(m):
        i = int(m.group(1))
        return "" if i in drop else f'<profile cell_id="{new_id[i]}"{m.group(2)}/>'
    pbody = re.sub(r'<profile cell_id="(\d+)"([^>]*)/>', pr_sub, pm.group(1)); x = x.replace(pm.group(1), pbody)
    assert len(re.findall(r'<profile cell_id=', x)) == len(keep) and len(re.findall(r'<cell id="\d+" voxel=', x)) == len(keep)
    rows = list(csv.reader(open(CELLS))); assert len(rows) == 3001
    with open(outdir / "cells.csv", "w", newline="") as f: w = csv.writer(f); w.writerow(rows[0]); [w.writerow(rows[1 + i]) for i in keep]
    cp = re.search(r'<cell_positions [^>]*>.*?</cell_positions>', x, re.S).group(0); folder = f'<folder>{CELLS.parent}</folder>'
    assert cp.count(folder) == 1 and '<filename>cells.csv</filename>' in cp and x.count(cp) == 1
    x = x.replace(cp, cp.replace(folder, f'<folder>{outdir}</folder>'))
    occ_before = len(set(hv.tolist())); occ_after = len(set(hv[keep].tolist())); assert occ_before == 1884
    return set_case(x, hosts=len(keep), occupied=occ_after), len(drop), occ_after

meta = {}; F41 = None
for lab, tag in (("felig_N788", "fel"), ("D98_Ec", "d98")):
    x0 = base(lab); f41 = focus41(x0); F41 = F41 or f41; assert f41 == F41
    c = (np.mean([v % 50 for v in f41]), np.mean([v // 50 for v in f41])); f150 = disk(c, 7.5); assert set(f41) <= set(f150)
    if tag == "fel":
        d = HERE / "inputs/PAR20_t2"; d.mkdir(parents=True, exist_ok=True); (d / "control.xml").write_text(set_case(x0, steps=20))
        meta["PAR20_t2"] = dict(rotulo=lab, origem=f"RH/{lab}_hb", tipo="paridade", steps=20)
        d = HERE / "inputs/fel_glc_ctrl"; d.mkdir(parents=True, exist_ok=True); (d / "control.xml").write_text(add_glucose(x0))
        meta["fel_glc_ctrl"] = dict(rotulo=lab, origem=f"RH/{lab}_hb", tipo="controle_glicose", steps=400, glicose_mM=GLC)
    for vas in ("perf", "avas"):
        for rname, vox in (("r075", f41), ("r150", f150)):
            arm = f"{tag}_{vas}_{rname}"; d = HERE / "inputs" / arm; d.mkdir(parents=True, exist_ok=True)
            x = network(set_case(add_glucose(x0), steps=STEPS), vox, 2 if vas == "perf" else 4, vas == "avas"); nd, occ = 0, 1884
            if vas == "avas": x, nd, occ = exclude_hosts(x, vox, d)
            assert str(RH) not in x and "tumor_sink" not in x
            (d / "control.xml").write_text(x)
            meta[arm] = dict(rotulo=lab, origem=f"RH/{lab}_hb", tipo="tumor_network", vascular=vas, foco=rname, voxels_foco=len(vox), celulas_por_voxel=2 if vas == "perf" else 4,
                             hosts_excluidos=nd, hosts=3000 - nd, voxels_ocupados=occ, steps=STEPS, start_step=START, glicose_mM=GLC, centro_foco=list(map(float, c)))
json.dump(meta, open(HERE / "inputs/arms.json", "w"), indent=1)
for k, v in meta.items(): print(k, {a: b for a, b in v.items() if a not in ("origem", "centro_foco")})
