#!/usr/bin/env python3
"""Construtor comum dos bracos "pnh cinetico": lobulo felig do RH (ja com o hematocrito do HB) + foco tumoral
perfundido so-tumor (hosts do foco NAO criados, sem wall_off) + troca de serina dos hosts pela lei cinetica
J = E - P*C (bloco <kinetic_exchange>, como no T5), com um fator multiplicativo sobre E.

E a composicao verbatim de tres passos ja usados: make_inputs.py do T2 (glicose 5,4 mM, <tumor_network>,
exclusao a priori dos hosts do foco), make_inputs_t3.py (pnh = o braco avascular sem os <wall_off>) e
make_inputs_t5.py (tarefa fixa -> lei cinetica). Nada e ajustado depois dos resultados.
Toda edicao e por string, com assercao. Paridade conferida em make_inputs_sx.py contra o T5."""
import csv, re
from pathlib import Path
import numpy as np

NB = Path(__file__).resolve().parents[1]; ROOT = NB.parent
RH = NB / "lobule_hb_rerun_ds_il_nu_2026_12_09"
CELLS = ROOT / "sample_projects_intracellular/fba/hepatic_lobule_dfba/config/cells.csv"
GLC = 5.4; START = 200; STEPS = 600; LAC = 0.193742561180696
E_FIXA = "0.22409999999999997"   # valor exato da tarefa fixa do RH, o E do T5
P_KT = "0.82629"                 # extracao de Felig, KT
MAP = [("R_EX_o2_e", "oxygen"), ("R_EX_glc_e", "glucose"), ("R_EX_lac_L_e", "lactate"), ("R_EX_ser_L_e", "serine"), ("R_EX_gln_L_e", "glutamine"),
       ("R_EX_glu_L_e", "glutamate"), ("R_EX_nh4_e", "ammonia"), ("R_EX_ala_L_e", "alanine"), ("R_EX_asp_L_e", "aspartate"), ("R_EX_asn_L_e", "asparagine"),
       ("R_EX_tyr_L_e", "tyrosine"), ("R_EX_phe_L_e", "phenylalanine"), ("R_EX_gly_e", "glycine"), ("R_EX_arg_L_e", "arginine"), ("R_EX_orn_e", "ornithine"),
       ("R_EX_urea_e", "urea"), ("R_EX_co2_e", "CO2")]


def base(here):
    """control.xml do RH felig_N788_hb com as saidas redirecionadas para esta pasta."""
    x = (RH / "inputs/felig_N788_hb/control.xml").read_text()
    o_old = f'output="{RH / "runs"}"'; f_old = f'<folder>{RH / "runs"}</folder>'
    assert x.count(o_old) == 1 and x.count(f_old) == 1
    x = x.replace(o_old, f'output="{here / "runs"}"').replace(f_old, f'<folder>{here / "runs"}</folder>')
    assert str(RH) not in x
    return x


def focus41(x):
    """Os 41 voxels do foco original, lidos do <tumor_sink> do RH (mesma lista do T2/T3/T4/T5)."""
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


def network(x, here, vox, cells):
    """<tumor_sink> -> <tumor_network> (MCF7). Sem <wall_off>: perfundido so-tumor, como o pnh do T3."""
    blk = re.search(r'<tumor_sink [^>]*>.*?</tumor_sink>', x, re.S).group(0)
    el = (f'<tumor_network file="{here / "mcf7_base.lp.txt"}" gDW_ng_per_cell="0.2" serine_Km_mM="0.0128" lactate_reaction="R_EX_lac_L_e" '
          f'lactate_fixed="{LAC!r}" start_step="{START}">' + "".join(f'<map reaction="{r}" field="{f}" />' for r, f in MAP)
          + "".join(f'<voxel id="{v}" cells="{cells}" />' for v in vox) + '</tumor_network>')
    assert x.count(blk) == 1
    return x.replace(blk, el)


def exclude_hosts(x, vox, outdir):
    """Hosts dos voxels do foco NAO criados (geometria so-tumor a priori autorizada), com renumeracao."""
    fz = re.search(r'<frozen_inputs>(.*?)</frozen_inputs>', x, re.S); cells = re.findall(r'<cell id="(\d+)" voxel="(\d+)">', fz.group(1))
    assert [int(c) for c, _ in cells] == list(range(3000)); hv = np.array([int(v) for _, v in cells])
    drop = set(np.where(np.isin(hv, vox))[0].tolist()); keep = [i for i in range(3000) if i not in drop]
    new_id = {old: k for k, old in enumerate(keep)}
    def fz_sub(m):
        i = int(m.group(1))
        return "" if i in drop else f'<cell id="{new_id[i]}" voxel="{m.group(2)}">{m.group(3)}</cell>'
    x = x.replace(fz.group(1), re.sub(r'<cell id="(\d+)" voxel="(\d+)">(.*?)</cell>', fz_sub, fz.group(1), flags=re.S))
    pm = re.search(r'<capacity_maps>(.*?)</capacity_maps>', x, re.S)
    def pr_sub(m):
        i = int(m.group(1))
        return "" if i in drop else f'<profile cell_id="{new_id[i]}"{m.group(2)}/>'
    x = x.replace(pm.group(1), re.sub(r'<profile cell_id="(\d+)"([^>]*)/>', pr_sub, pm.group(1)))
    assert len(re.findall(r'<profile cell_id=', x)) == len(keep) and len(re.findall(r'<cell id="\d+" voxel=', x)) == len(keep)
    rows = list(csv.reader(open(CELLS))); assert len(rows) == 3001
    with open(outdir / "cells.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(rows[0]); [w.writerow(rows[1 + i]) for i in keep]
    cp = re.search(r'<cell_positions [^>]*>.*?</cell_positions>', x, re.S).group(0); folder = f'<folder>{CELLS.parent}</folder>'
    assert cp.count(folder) == 1 and '<filename>cells.csv</filename>' in cp and x.count(cp) == 1
    x = x.replace(cp, cp.replace(folder, f'<folder>{outdir}</folder>'))
    occ_after = len(set(hv[keep].tolist())); assert len(set(hv.tolist())) == 1884
    return set_case(x, hosts=len(keep), occupied=occ_after), len(drop), occ_after


def kinetic(x, fator):
    """Tarefa fixa de serina -> lei cinetica J = E - P*C, com E multiplicado por `fator` nos exportadores."""
    sf = '<field name="serine" reaction="EX_HC00068_s" C="3" N="1" uptake="false" />'; assert x.count(sf) == 1
    x = x.replace(sf, sf.replace('uptake="false"', 'uptake="true"'))
    prof = re.findall(r'<profile cell_id="(\d+)"[^>]*serine_task="([^"]+)"[^>]*/>', x); nprof = len(re.findall(r'<profile ', x))
    assert len(prof) == nprof and [int(c) for c, _ in prof] == list(range(nprof))
    exp = [int(c) for c, v in prof if float(v) > 0]
    assert set(v for _, v in prof if float(v) > 0) == {E_FIXA} and all(float(v) == 0 for _, v in prof if float(v) <= 0)
    x, n = re.subn(r' serine_task="[^"]+"', "", x); assert n == nprof and "serine_task" not in x
    E = repr(float(E_FIXA) * fator)
    blk = (f'<kinetic_exchange field="serine" E_default="0.0" P_default="{P_KT}">'
           + "".join(f'<host id="{c}" E="{E}" P="{P_KT}" />' for c in exp) + "</kinetic_exchange>")
    assert x.count("</finite_resource_control>") == 1 and "kinetic_exchange" not in x
    return x.replace("</finite_resource_control>", blk + "</finite_resource_control>"), len(exp), float(E)


def build(here, outdir, vox, cells, fator):
    """Braco completo. Devolve (xml, metadados)."""
    outdir.mkdir(parents=True, exist_ok=True)
    x = network(set_case(add_glucose(base(here)), steps=STEPS), here, vox, cells)
    x, ndrop, occ = exclude_hosts(x, vox, outdir)
    x, nexp, E = kinetic(x, fator)
    assert "tumor_sink" not in x and str(RH) not in x and 'steps="600"' in x and 'start_step="200"' in x and 'dt="0.02"' in x
    assert "o2_forced" not in x
    return x, dict(voxels_foco=len(vox), celulas_por_voxel=cells, hosts_excluidos=ndrop, hosts=3000 - ndrop, voxels_ocupados=occ,
                   exportadores=nexp, E=E, E_fator=fator, P=float(P_KT), steps=STEPS, start_step=START, glicose_mM=GLC,
                   vascular="perf_so_tumor", lei="cinetica J = E - P*C")
