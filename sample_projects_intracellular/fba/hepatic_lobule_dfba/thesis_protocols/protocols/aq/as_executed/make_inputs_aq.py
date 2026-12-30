#!/usr/bin/env python3
"""Inputs for protocol AQ: two T5 corners re-run with a declared extracellular aqueous fraction.

Asserted text edits on each T5 control.xml:
  (1) paths rewritten from the T5 folder to this one;
  (2) attribute aqueous_fraction="<phi>" added to <finite_resource_control ...>;
  (3) every value of <initial_stocks> multiplied by phi, so the arm STARTS at the same concentrations
      as its T5 reference (the stocks were written as concentration x 0.008 nL).
Nothing else changes: same engine inputs, same hosts, same kinetic_exchange block, same tumour network,
dt 0.02, 600 steps, tumour from step 200.
"""
import json, re, shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
T5 = HERE.parent / "lobule_tumor_t5_2026_12_11"
SRC = {"perf2": "kin_perf2_r150", "pnh2": "kin_pnh2_r150"}
PHI = {"050": 0.50, "020": 0.20}
REF_UM = {"perf2": 17.384379519296484, "pnh2": 10.756773889482089}  # SCORES_T5.json, fraction 1.0

meta = {}
for tag, phi in PHI.items():
    for short, src in SRC.items():
        arm = f"aq{tag}_{short}"
        s = (T5 / "inputs" / src / "control.xml").read_text()
        d = HERE / "inputs" / arm
        d.mkdir(parents=True, exist_ok=True)

        if (T5 / "inputs" / src / "cells.csv").exists():
            shutil.copyfile(T5 / "inputs" / src / "cells.csv", d / "cells.csv")
            assert s.count(f"{T5}/inputs/{src}<") == 1
            s = s.replace(f"{T5}/inputs/{src}<", f"{HERE}/inputs/{arm}<")
        s = s.replace(str(T5) + "/", str(HERE) + "/")
        assert str(T5) not in s, "a T5 path survived"

        # (2) declare the aqueous fraction
        m = re.search(r"<finite_resource_control [^>]*>", s)
        # note: this folder's own name contains "aqueous_fraction", so the check is on the tag, not on the file
        assert m and 'aqueous_fraction="' not in m.group(0) and s.count("<finite_resource_control ") == 1
        s = s.replace(m.group(0), m.group(0)[:-1] + f' aqueous_fraction="{phi}">', 1)

        # (3) scale the initial stocks by phi
        blk = re.search(r"<initial_stocks>(.*?)</initial_stocks>", s, re.S)
        assert blk
        rows = re.findall(r'<voxel id="(\d+)">([^<]*)</voxel>', blk.group(1))
        assert len(rows) == 2500 and [int(i) for i, _ in rows] == list(range(2500))
        cache = {}

        def scale(mo):
            vals = mo.group(2)
            if vals not in cache:
                cache[vals] = " ".join(repr(float(x) * phi) for x in vals.split())
            return f'<voxel id="{mo.group(1)}">{cache[vals]}</voxel>'

        new, n = re.subn(r'<voxel id="(\d+)">([^<]*)</voxel>', scale, blk.group(0))
        assert n == 2500
        s = s.replace(blk.group(0), new, 1)
        chk = re.findall(r'<voxel id="\d+">([^<]*)</voxel>', re.search(r"<initial_stocks>(.*?)</initial_stocks>", s, re.S).group(0))
        assert len(chk) == 2500 and set(chk) == set(cache.values()), "stock rewriting left rows unscaled"
        ref = [float(x) for x in rows[0][1].split()]
        got = [float(x) for x in chk[0].split()]
        assert all(abs(g - r * phi) <= 1e-18 + 1e-15 * abs(r * phi) for r, g in zip(ref, got)), "stock scaling is wrong"

        # untouched invariants
        assert 'steps="600"' in s and 'start_step="200"' in s and 'dt="0.02"' in s and "kinetic_exchange" in s
        (d / "control.xml").write_text(s)

        nprof = len(re.findall(r"<profile ", s))
        meta[arm] = dict(origem=f"lobule_tumor_t5_2026_12_11/{src}", rotulo="felig_N788", aqueous_fraction=phi,
                         voxel_aqueous_nL=0.008 * phi, hosts=nprof, hepatocitos_no_foco=(short == "perf2"),
                         hosts_nao_criados_no_foco=(0 if short == "perf2" else 286), referencia_phi1_uM=REF_UM[short])
        print(arm, "phi", phi, "hosts", nprof, "stocks scaled, ref", REF_UM[short], "uM")

json.dump(meta, open(HERE / "inputs/arms.json", "w"), indent=1)
print("wrote inputs/arms.json")
