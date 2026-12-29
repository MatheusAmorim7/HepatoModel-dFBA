#!/bin/bash
# Portable build of the thesis engine. Usage:  bash engine/build_engine.sh t3 [output_binary]
#   t3  : THE engine. It runs all 14 protocols. Protocol UN (verification/) reran with it the 64 arms first run with the older engines:
#         bit-identical outputs (14 arms complete, 50 on their first 10 steps).
#   aq  : t3 plus ONE optional attribute, <finite_resource_control aqueous_fraction="...">, default 1.0 (the extracellular aqueous volume of a voxel is
#         0.008 nL x fraction; t3 hard-codes the full 0.008 nL). Needed only by protocol `aq`; at fraction 1.0 it is the same program as t3 (see README).
#   ts2 / kt / hb / t2 : older versions of the same code (each added an optional XML feature), kept only as provenance; you do not need them.
#   They still build (engine/build_engine.sh <ts2|kt|hb|t2>) if you want to check the history.
# Same g++ flags and link line as the original recipe. It links against the PhysiCell objects built in the repository root
# (BioFVM/core/modules are NOT modified); if they are missing it builds them with the project Makefile (a few minutes).
# Prerequisites (Ubuntu/Colab): g++ make coinor-libclp-dev coinor-libcoinutils-dev libsbml5-dev liblapack-dev libxml2-dev libbz2-dev zlib1g-dev
#   (scripts/setup_ubuntu.sh of the project installs them).
set -e
E=${1:?usage: bash build_engine.sh t3 [output_binary]}
H=$(cd "$(dirname "$0")" && pwd); PKG=$(dirname "$H"); PRJ=$(dirname "$PKG"); R=$(cd "$PRJ/../../.." && pwd)
SD=$H/$E; [ -d "$SD" ] || { echo "unknown engine '$E' (have: $(ls $H | grep -v '\.' | tr '\n' ' '))"; exit 2; }
SRC=$(ls "$SD"/main_*.cpp); OUT=${2:-$PKG/build/native_$E}; mkdir -p "$(dirname "$OUT")"
ALL="BioFVM_vector BioFVM_mesh BioFVM_microenvironment BioFVM_solvers BioFVM_matlab BioFVM_utilities BioFVM_basic_agent BioFVM_MultiCellDS BioFVM_agent_container pugixml PhysiCell_phenotype PhysiCell_cell_container PhysiCell_standard_models PhysiCell_cell PhysiCell_custom PhysiCell_utilities PhysiCell_constants PhysiCell_basic_signaling PhysiCell_signal_behavior PhysiCell_rules PhysiCell_SVG PhysiCell_pathology PhysiCell_MultiCellDS PhysiCell_various_outputs PhysiCell_pugixml PhysiCell_settings PhysiCell_geometry custom dfba_Metabolite dfba_Reaction dfba_Solution dfba_Model dfba_intracellular"
MISSING=0; OBJ=""; for o in $ALL; do OBJ="$OBJ $R/$o.o"; [ -f "$R/$o.o" ] || MISSING=1; done
if [ $MISSING = 1 ]; then echo "[build_engine] PhysiCell objects missing: building them (make -C project objects)"; make -C "$PRJ" objects -j"$(nproc)"; fi
cd "$PRJ"
echo "[build_engine] g++ $E -> $OUT"
g++ -march=native -O3 -fomit-frame-pointer -mfpmath=both -m64 -std=c++11 -DADDON_PHYSIDFBA -fopenmp -I"$R/addons/dFBA/src" -I"$R" -I. -I"$SD" -o "$OUT" $OBJ "$SRC" \
  -L"$R/addons/dFBA/ext/libsbml/lib" -lClp -lClpSolver -lCoinUtils -llapack -lsbml-static -lxml2 -lbz2 -lz \
  -Wl,--wrap=_ZN6BioFVM11Basic_Agent29simulate_secretion_and_uptakeEPNS_16MicroenvironmentEd -Wl,--wrap=_ZN6BioFVM16Microenvironment24simulate_diffusion_decayEd -Wl,--wrap=_Z32custom_microenvironment_functiond
echo "[build_engine] ok: $OUT"; sha256sum "$OUT"
