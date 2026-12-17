#!/usr/bin/env python3
"""Entradas T3, derivadas das entradas T2 v2 por edicoes de texto afirmadas.
A) pnh (perfundido so-tumor): braco avascular do T2 sem os <wall_off> (mesmos hosts excluidos, 4 celulas/voxel), dt 0,02, 600 passos.
B) dt 0,005: fel_avas_r075_dt005 (referencia de dt), fel_avas_r075_ocr e fel_avas_r150_ocr (O2 forcado 1,17 mmol/gDW/h, ordem zero ate o estoque), 1600 passos, tumor no 800.
PAR_t3: T2 fel_perf_r075 com 220 passos (paridade de native_t3 sem o atributo novo)."""
import json, re, shutil
from pathlib import Path
HERE = Path(__file__).resolve().parent; T2 = HERE.parent / "lobule_tumor_network_2026_12_10"; T2s, T3s = str(T2), str(HERE)
META2 = json.load(open(T2 / "inputs/arms.json"))
OCR = 1.95 * 60 / 100      # Grimes 2014: 1,95 mM/min a phi=1; 0,2 ng/2 pL = 100 g DW/L -> 1,17 mmol/gDW/h
ARMS = {"PAR_t3": ("fel_perf_r075", "par"),
        "fel_pnh_r075": ("fel_avas_r075", "pnh"), "fel_pnh_r150": ("fel_avas_r150", "pnh"),
        "d98_pnh_r075": ("d98_avas_r075", "pnh"), "d98_pnh_r150": ("d98_avas_r150", "pnh"),
        "fel_avas_r075_dt005": ("fel_avas_r075", "dt005"), "fel_avas_r075_ocr": ("fel_avas_r075", "ocr"), "fel_avas_r150_ocr": ("fel_avas_r150", "ocr")}
meta = {}
for arm, (src, kind) in ARMS.items():
    s = (T2 / "inputs" / src / "control.xml").read_text(); d = HERE / "inputs" / arm; d.mkdir(parents=True, exist_ok=True); n0 = s
    if (T2 / "inputs" / src / "cells.csv").exists():
        shutil.copyfile(T2 / "inputs" / src / "cells.csv", d / "cells.csv")
        assert s.count(f"{T2s}/inputs/{src}<") == 1; s = s.replace(f"{T2s}/inputs/{src}<", f"{T3s}/inputs/{arm}<")
    s = s.replace(T2s + "/", T3s + "/"); assert T2s not in s
    case = re.search(r'<case [^>]*/>', s).group(0); tn = re.search(r'<tumor_network [^>]*>', s).group(0)
    if kind == "par":
        assert 'steps="600"' in case; s = s.replace(case, case.replace('steps="600"', 'steps="220"'))
    if kind == "pnh":
        k = s.count("<wall_off "); assert k == META2[src]["voxels_foco"]; s = re.sub(r'<wall_off voxel="\d+" />', "", s); assert "<wall_off" not in s
    if kind in ("dt005", "ocr"):
        assert 'dt="0.02"' in case and 'steps="600"' in case and 'start_step="200"' in tn
        s = s.replace(case, case.replace('dt="0.02"', 'dt="0.005"').replace('steps="600"', 'steps="1600"'))
        new_tn = tn.replace('start_step="200"', 'start_step="800"')
        if kind == "ocr": new_tn = new_tn.replace('start_step="800"', f'start_step="800" o2_forced_mmol_gDW_h="{OCR!r}" o2_reaction="R_EX_o2_e"')
        s = s.replace(tn, new_tn)
    (d / "control.xml").write_text(s)
    m = dict(META2[src]); m.update(origem_T2=src, tipo_T3=kind, rotulo=META2[src]["rotulo"])
    if kind == "par": m["steps"] = 220
    if kind == "pnh": m["vascular"] = "perf_so_tumor"
    if kind in ("dt005", "ocr"): m.update(dt=0.005, steps=1600, start_step=800)
    if kind == "ocr": m["o2_forcado_mmol_gDW_h"] = OCR
    meta[arm] = m; print(arm, kind, "case:", re.search(r'<case [^>]*/>', s).group(0)[:200])
json.dump(meta, open(HERE / "inputs/arms.json", "w"), indent=1)
