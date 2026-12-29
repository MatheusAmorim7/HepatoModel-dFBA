# Hepatic lobule dFBA — a PhysiCell sample project

A PhysiCell + dFBA model of a post-absorptive human liver lobule. It has 3,000 hepatocyte agents on a 50 × 50 voxel domain. Each agent has a 225-reaction
metabolic network derived from **HepatoNet1**. Blood moves serially from the portal to the central vein through finite stocks, with enzyme zonation and an
ATP-maintenance level calibrated to hepatic O₂ consumption. A tumour focus can be placed in the lobule. The thesis question is *whether the liver
supplies serine to liver metastases of pancreatic cancer*.

> **Status: exploratory.** Nothing here is a validated or calibrated result. Parameters such as the transport conductances are inherited, not measured.
> Every scenario was run with predictions registered **before** the run, and the failed predictions are reported (`thesis_protocols/`, `docs/`).

This tutorial follows the usual PhysiCell workflow (*load a sample project → `make` → `./project`*), adapted to this model.

## 1. Requirements
Ubuntu 22.04/24.04, or Windows with **WSL2 + Ubuntu**. We tested on Ubuntu 24.04 (WSL2) with g++ 13. macOS and native Windows are not tested.
```bash
sudo apt install g++ make coinor-libclp-dev coinor-libcoinutils-dev libsbml5-dev liblapack-dev libxml2-dev libbz2-dev zlib1g-dev python3-pip
pip install numpy scipy pandas cobra matplotlib       # config generation and the export to PhysiCell Studio format
```
`make -C sample_projects_intracellular/fba/hepatic_lobule_dfba deps` does both, and installs only what is missing.
If your Python modules live in a virtualenv, add `PY=/path/to/python` to the `make hepatic-lobule-sample` and `./project` commands below.
You need about 1.2 GB of RAM per run.

## 2. Get the code
```bash
git clone --depth 1 --branch lobule-dfba-reproducible https://github.com/MatheusAmorim7/HepatoModel-dFBA.git
cd HepatoModel-dFBA
```
Always use `--depth 1`: the full history of the PhysiCell fork is about 1 GB.

## 3. Build and run (the PhysiCell way)
From the repository root:
```bash
make list-projects            # the sample project of this fork
make hepatic-lobule-sample    # loads the model into the root folder (main.cpp, src/, scripts/, config/PhysiCell_settings.xml)
make                          # compiles ./project (the first time also compiles PhysiCell and the dFBA addon: about 2 min with make -j4)
./project                     # runs the default scenario: the calibrated lobule, 3,000 hepatocytes (300 steps, about 11-13 min on one core, about 1 GB of RAM)
```
`./project` reads `config/PhysiCell_settings.xml`. It writes the raw results to `output/raw/`:
- `ledger.csv`: a mass balance per step and field;
- `states.f64.gz`, `fluxes.f64.gz`, `vessel.f64.gz`: the raw state, flux and vessel series;
- `summary.json`.

It then converts them to standard PhysiCell output in `output/` (`output0000000N.xml` + `.mat`). `./project other_config.xml` runs another configuration.

**How a step works.** Time advances in steps of `dt` minutes. In each occupied voxel, one joint linear program (L1 objective) shares the voxel's finite
stock among its hepatocytes. A step is accepted only if every LP is feasible: it is an atomic transaction, and nothing is repaired or clipped.
If a step is rejected, the program exits with code 42 and writes `rejection.json`. A rejection is a result, not a crash. Blood transport is serial and
implicit, with a mass-balance certificate per field. One model flux unit = 0.12 pmol/h per hepatocyte.

## 4. Look at the results in PhysiCell Studio
Open PhysiCell Studio, go to the **Plot** tab and choose the `output/` folder.
- **Substrates:** the 25 fields, in mM (e.g. oxygen, lactate, glycerol, ammonia, serine).
- **Cells:** colour by `segment_PP0_to_PC7` (0 = periportal … 7 = central) or by the flux variables (e.g. `PEPCK_r0123`, `glucose_export`, `O2_flux`, `urea_export`).

Keep in mind:
- Studio only **displays** what `./project` computed.
- Cells do not move, divide or die. Transport is the serial blood flow, not PhysiCell diffusion.
- Inside one voxel, the split of a flux among its hepatocytes is a degenerate LP choice (the voxel total is determined). Read per-voxel or per-segment aggregates.
- The export format was checked with Studio's own reader (`pyMCDS`) when the export script was written. We did not test the graphical interface.

## 5. Run the thesis scenarios with the same `./project`
The thesis results come from 15 protocols (97 scenario "arms"): enzyme zonation, the urea and nitrogen budget, the oxygen and haematocrit correction,
the tumour focus (avascular, vessel versus hosts, focus size, export capacity, position). Every arm ships with its input and our reference output in
[`thesis_protocols/`](thesis_protocols/). The `./project` you just built is the engine (`t3`) that runs all of them **except `aq`** (the aqueous-fraction test), which needs its own engine variant: `bash thesis_protocols/engine/build_engine.sh aq`, then `run_arm.py aq <arm>` without `--engine ./project` (`t3` does not read `aqueous_fraction` and would run that arm at fraction 1.0). See `thesis_protocols/README.md`.
```bash
T=sample_projects_intracellular/fba/hepatic_lobule_dfba/thesis_protocols
python3 $T/tools/run_arm.py sx sx_r075_E100 --engine ./project --steps 5     # quick check: first 5 steps (about 1 min; the tumour enters at step 200)
python3 $T/tools/verify_arm.py sx sx_r075_E100                               # must end with REPRODUCED
python3 $T/tools/run_arm.py sx sx_r075_E100 --engine ./project               # the whole arm (600 steps, 30-80 min, about 1.2 GB)
python3 $T/tools/focus_serine.py sx sx_r075_E100                             # headline number: serine in the tumour focus, next to ours
```
The protocols and arms are listed in `thesis_protocols/protocols.json`. Each protocol folder has the predictions registered before the run
(`PROTOCOL_*.md`), the report (`RESULTADOS_PT.md`, in Portuguese) and the scores. See [`thesis_protocols/README.md`](thesis_protocols/README.md)
for what was verified and how the comparison works.

## 6. Makefile rules (repository root)
| Rule | What it does |
|---|---|
| `make list-projects` | lists the sample projects of this fork |
| `make hepatic-lobule-sample` | loads this model into the root folder. It backs up `config/PhysiCell_settings.xml`, like the PhysiCell `*-sample` rules |
| `make` | compiles `./project` (without a loaded project, only the shared PhysiCell/dFBA objects) |
| `./project [config.xml]` | runs the model; the default is `config/PhysiCell_settings.xml` |
| `make clean` | removes the object files and `./project` |
| `make data-cleanup` | empties `output/` |
| `make reset` | unloads the model and restores `config/PhysiCell_settings.xml` |

## 7. What is where
| Path | Content |
|---|---|
| `thesis_protocols/engine/t3/main_t3.cpp` + `src/` | the model program (what `make hepatic-lobule-sample` loads as `main.cpp`) |
| `config/` | host networks (`host_atpm21.6.xml`: 225 reactions, ATPM 21.6), hepatocyte positions (`cells.csv`), base configuration |
| `scripts/` | `make_configs.py` (writes the configurations), `export_physicell.py` (Studio format), analysis helpers |
| `thesis_protocols/` | the 15 thesis protocols: inputs, reference outputs, predictions, reports, `run_arm.py` / `verify_arm.py` |
| `docs/`, `results/reference/` | the earlier zonation, vascular and ATP-calibration protocols (November 2026) and their reference figures |

The project folder also has its own `Makefile` (`make quick`, `make reproduce-zonation|emergent|atp`). It rebuilds those November arms with the
project's `main.cpp`, an earlier version of the same program. It is kept unchanged for provenance and is not needed for this tutorial.
`legacy/` (repository root) holds an older model and is not used here.

## Provenance and citation
The network comes from HepatoNet1 (Gille et al., Mol Syst Biol 2010). The compact host and its additions are documented in `config/PACKAGE.json` and
`config/NATIVE_REQUIREMENTS.md`. Public data only. Built on PhysiCell (BSD-3; see the licences in the repository root). If you use this project, please
cite PhysiCell (Ghaffarizadeh et al., PLoS Comput Biol 2018) and HepatoNet1.
