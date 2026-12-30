#!/usr/bin/env python3
"""Build the engine variant `aq` from the sealed t3 sources, by asserted text edits only.

What changes: the extracellular aqueous volume per voxel, hard-coded as 0.008 nL (the FULL 20x20x20 um voxel),
becomes VAQ = 0.008 * aqueous_fraction, read from the <finite_resource_control aqueous_fraction="..."> attribute
and defaulting to 1.0. VAQ is the ONLY conversion between amounts (pmol, what the LP sees) and concentrations
(mM, what the transport and the two kinetic laws see), so one constant covers every place it is used:
  1) the native-writer drift check,          2) read of the BioFVM field into amounts,
  3) write-back of amounts into the field,   4) the serial-sinusoid transport (call site and class member `vox`),
  5) the tumour Michaelis-Menten serine uptake,
  6) the tumour LP serine lower bound,       7) the host kinetic exchange law J = E - P*C.
Nothing else changes: the LP, the bounds, the tasks and the mass ledgers all work on amounts.

With aqueous_fraction=1 every expression evaluates the same double as before (0.008*1.0 == 0.008 exactly, and
IEEE multiply/divide are exactly rounded), so the variant must reproduce t3 bit for bit; AQ-0 checks that.
"""
import hashlib, shutil, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
T3 = HERE.parents[1] / "sample_projects_intracellular/fba/hepatic_lobule_dfba/thesis_protocols/engine/t3"


def sha(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sub(text, old, new, n=1, what=""):
    assert text.count(old) == n, f"{what}: expected {n} occurrence(s) of {old!r}, found {text.count(old)}"
    return text.replace(old, new)


# ------------------------------------------------------------------ vascular header
v = (T3 / "vascular_t2.h").read_text()
print("source vascular_t2.h sha256", sha(T3 / "vascular_t2.h"))
# The class already uses the member `vox` in every expression, so only the constructor signature changes.
v = sub(
    v,
    "SerialTransport(double step,double edge_conductance,double wall_conductance,double sector_flow,double node_volume,"
    "const std::vector<int>& nodes,const std::vector<double>& wall)\n        :dt(step),ge(edge_conductance),"
    "gw(wall_conductance),Fs(sector_flow),V(node_volume),node_of(nodes),",
    "SerialTransport(double step,double edge_conductance,double wall_conductance,double sector_flow,double node_volume,"
    "const std::vector<int>& nodes,const std::vector<double>& wall,double voxel_volume=.008)\n        :dt(step),ge(edge_conductance),"
    "gw(wall_conductance),Fs(sector_flow),V(node_volume),vox(voxel_volume),node_of(nodes),",
    what="ctor signature",
)
# `vox` keeps its in-class initialiser as documentation of the default; the member-init list now sets it.
assert "double dt,ge,gw,Fs,V,vox=.008;" in v
v = v.replace(
    "// Phase C: serial-compartment sinusoid transport for ONE field",
    "// AQ variant of vascular_t2.h: the tissue voxel volume `vox` is now a constructor argument (default .008 nL, the\n"
    "// value t3 hard-codes), so an aqueous fraction below 1 can be declared. Every expression is textually unchanged.\n"
    "// Phase C: serial-compartment sinusoid transport for ONE field",
)
(HERE / "vascular_aq.h").write_text(v)

# ------------------------------------------------------------------ main
m = (T3 / "main_t3.cpp").read_text()
print("source main_t3.cpp sha256", sha(T3 / "main_t3.cpp"))
m = sub(m, '#include "vascular_t2.h"', '#include "vascular_aq.h"', what="include")

# file-scope VAQ, declared before the first use (the native-writer wrap)
anchor = 'extern "C" void __wrap__ZN6BioFVM11Basic_Agent29simulate_secretion_and_uptakeEPNS_16MicroenvironmentEd'
m = sub(
    m,
    anchor,
    "// AQ: extracellular aqueous volume per voxel, in nL. 0.008 nL is the full 20x20x20 um voxel, which is what t3\n"
    "// assumes (aqueous fraction 1). main() overwrites it from <finite_resource_control aqueous_fraction=...> before\n"
    "// any step runs. It is the single amount<->concentration conversion of the whole program.\n"
    "static double VAQ=.008;\n" + anchor,
    what="VAQ declaration",
)

# the seven conversions
m = sub(m, 'diff(before,(*m)(voxel))*.008', 'diff(before,(*m)(voxel))*VAQ', what="writer drift")
m = sub(m, 'a[v][f]=microenvironment(v)[fields[f].density]*.008;', 'a[v][f]=microenvironment(v)[fields[f].density]*VAQ;', what="field read")
m = sub(m, 'microenvironment(v)[fields[f].density]=q[v][f]/.008;', 'microenvironment(v)[fields[f].density]=q[v][f]/VAQ;', what="field write-back (setup)")
m = sub(m, 'c_old[v]=q[v][f]/.008;', 'c_old[v]=q[v][f]/VAQ;', what="transport input")
m = sub(m, 'available[v][f]=c_new[v]*.008;', 'available[v][f]=c_new[v]*VAQ;', what="transport output")
m = sub(m, 'double C=available[v][TF]/.008;', 'double C=available[v][TF]/VAQ;', what="tumour MM uptake")
m = sub(m, 'double C=av/.008;', 'double C=av/VAQ;', what="tumour LP serine bound")
m = sub(m, 'double C=available[vox[c]][KF]/.008;', 'double C=available[vox[c]][KF]/VAQ;', what="host kinetic law")
m = sub(m, 'microenvironment(v)[fields[f].density]=next[v][f]/.008;', 'microenvironment(v)[fields[f].density]=next[v][f]/VAQ;', what="field write-back (step)")
assert ".008" not in m.replace("static double VAQ=.008;", "").replace("0.008 nL", ""), "a hard-coded .008 survived in main"

# read the fraction right after cfg is obtained, and pass the volume to both transport objects
m = sub(
    m,
    'need(cfg.attribute("metabolic_scheduler_control").as_bool(),"Not_root_dropin");',
    'need(cfg.attribute("metabolic_scheduler_control").as_bool(),"Not_root_dropin");'
    'const double PHI=cfg.attribute("aqueous_fraction").as_double(1.0);'
    'need(PHI>0.&&PHI<=1.,"Aqueous_fraction_range");VAQ=.008*PHI;'
    'std::cout<<"aqueous_fraction="<<std::setprecision(17)<<PHI<<" voxel_aqueous_nL="<<VAQ<<"\\n";',
    what="PHI read",
)
m = sub(m, "SerialTransport transport(dt,ge,gw,plasma/SerialTransport::SECT,Vnode,node_map,wallw);",
        "SerialTransport transport(dt,ge,gw,plasma/SerialTransport::SECT,Vnode,node_map,wallw,VAQ);", what="transport ctor")
m = sub(m, "SerialTransport transport_o2(dt,ge,gw,plasma/SerialTransport::SECT*(1+betaF),Vnode*(1+beta),node_map,wallw);",
        "SerialTransport transport_o2(dt,ge,gw,plasma/SerialTransport::SECT*(1+betaF),Vnode*(1+beta),node_map,wallw,VAQ);", what="transport_o2 ctor")
(HERE / "main_aq.cpp").write_text(m)

for f in ("tumor_lp.h", "cache_kt.h"):
    assert sha(HERE / f) == sha(T3 / f), f"{f} must stay byte-identical to the sealed t3 copy"

print("wrote main_aq.cpp sha256", sha(HERE / "main_aq.cpp"))
print("wrote vascular_aq.h sha256", sha(HERE / "vascular_aq.h"))
print("tumor_lp.h and cache_kt.h byte-identical to t3")
