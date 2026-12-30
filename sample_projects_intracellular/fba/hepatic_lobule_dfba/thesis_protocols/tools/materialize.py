#!/usr/bin/env python3
"""Materialise packaged inputs.

The packaged control.xml.gz files carry placeholders instead of machine paths:
  @PROJ@   the hepatic_lobule_dfba project folder (host network XML, cells)      @OUT@     the output folder of the protocol (also @OUT_FOREIGN@, see apply())
  @INPUTS@ the folder that holds <arm>/control.xml and <arm>/cells.csv           @ENGINE@  the engine folder (mcf7_base.lp.txt for tumour arms)
This tool writes real files for your machine.   usage:  tools/materialize.py <protocol> <arm> [<arm> ...|all] [--work DIR] [--steps N]
--steps N shortens the run (copy only; the packaged file is never changed). Protocols/arms: see protocols.json and `ls protocols/<protocol>/inputs`.
"""
import argparse, gzip, json, re, sys
from pathlib import Path
PKG = Path(__file__).resolve().parents[1]; PRJ = PKG.parent


def apply(txt, proj, out, inputs, engine, out_foreign=None):
    """@OUT_FOREIGN@ marks an output path that, in our original file, pointed to ANOTHER protocol's folder (a copy that had not been redirected;
    the engine takes the real output folder from the command line). Here it is redirected to your output folder."""
    txt = txt.replace("@OUT_FOREIGN@", str(out_foreign if out_foreign is not None else out))
    return txt.replace("@PROJ@", str(proj)).replace("@OUT@", str(out)).replace("@INPUTS@", str(inputs)).replace("@ENGINE@", str(engine))


def case_tag(txt):
    m = re.search(r"<case\b[^>]*>", txt, re.S); assert m, "no <case> tag in control.xml"; return m


def case_label(txt):
    m = re.search(r'\blabel="([^"]+)"', case_tag(txt).group(0)); assert m, "no label in <case>"; return m.group(1)


def set_steps(txt, n):
    m = case_tag(txt); tag = m.group(0); new, k = re.subn(r'\bsteps="\d+"', f'steps="{int(n)}"', tag); assert k == 1, "steps attribute not found once in <case>"
    return txt[:m.start()] + new + txt[m.end():]


def protocols(): return json.load(open(PKG / "protocols.json"))


def arms_of(proto): return sorted(p.name for p in (PKG / "protocols" / proto / "inputs").iterdir() if (p / "control.xml.gz").exists())


def materialize(proto, arm, work, steps=None):
    meta = protocols()[proto]; d = PKG / "protocols" / proto / "inputs" / arm
    assert (d / "control.xml.gz").exists(), f"{proto}/{arm}: not in the package (arms: {arms_of(proto)})"
    wp = Path(work).resolve() / proto; out, inputs, engine = wp / "out", wp / "inputs", PKG / "engine" / meta["engine"]
    txt = apply(gzip.decompress((d / "control.xml.gz").read_bytes()).decode(), PRJ, out, inputs, engine)
    if steps: txt = set_steps(txt, steps)
    (inputs / arm).mkdir(parents=True, exist_ok=True); (out / arm).mkdir(parents=True, exist_ok=True)
    (inputs / arm / "control.xml").write_text(txt)
    if (d / "cells.csv.gz").exists(): (inputs / arm / "cells.csv").write_bytes(gzip.decompress((d / "cells.csv.gz").read_bytes()))
    return dict(control=inputs / arm / "control.xml", label=case_label(txt), outdir=out / arm, engine=meta["engine"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("protocol"); ap.add_argument("arms", nargs="+"); ap.add_argument("--work", default=str(PKG / "work")); ap.add_argument("--steps", type=int)
    a = ap.parse_args(); arms = arms_of(a.protocol) if a.arms == ["all"] else a.arms
    for arm in arms: r = materialize(a.protocol, arm, a.work, a.steps); print(f"{a.protocol}/{arm}: {r['control']}  label={r['label']}  engine={r['engine']}")
