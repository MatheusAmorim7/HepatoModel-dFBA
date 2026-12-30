# Thesis reproduction package: hepatic lobule, PhysiCell + dFBA

This folder lets someone who has the PhysiCell-dFBA fork **build one engine, rerun the arms and compare with our reference** for the results of the
thesis project (postabsorptive liver lobule with 3,000 hepatocyte agents, each with a 225-reaction network derived from HepatoNet1; question: *does the liver supply serine to
pancreatic-cancer liver metastases?*). It adds to, and does not replace, the project in the parent folder (`../README.md`).

> **Exploratory model.** Nothing here is a validated or calibrated result. Runs are numerical executions of explicit hypotheses with predictions registered
> **before** each run; the predictions that failed are reported in each protocol. Public data only.

## Three levels of reproduction

| Level | What you do | Time | Needs |
|---|---|---|---|
| **0. Read** | `protocols/<name>/PROTOCOL_*.md` (predictions fixed before the run), `RESULTADOS_PT.md` (results, in Portuguese), `SCORES_*.json` (numbers) | minutes | nothing |
| **1. Smoke test** | build the engine, run a few steps of one arm, compare with the reference (`REPRODUCED`) | ~10 min the first time (the compile dominates) | Ubuntu or WSL2 |
| **2. One full arm** | 400–600 steps of one arm (30–80 min on one core, ~1.2 GB of raw output) and its headline number | ~1 h | the same, 2 GB free disk |
| **3. A whole protocol or all 128 arms** | the commands below in a loop | hours to days | the same |

### Commands (Ubuntu / WSL2)
If you followed the PhysiCell-style tutorial of the parent folder (`make hepatic-lobule-sample && make`), your `./project` **is** the unified engine (`unified`): from the repository root, add `--engine ./project` to `run_arm.py` (see `../README.md`, section 5). Otherwise, build the unified engine here:
```bash
git clone --depth 1 --branch lobule-dfba-reproducible https://github.com/MatheusAmorim7/HepatoModel-dFBA.git     # always --depth 1: the full history is ~1 GB
cd HepatoModel-dFBA/sample_projects_intracellular/fba/hepatic_lobule_dfba
./scripts/setup_ubuntu.sh                                  # apt packages (Clp, CoinUtils, libSBML, LAPACK) + numpy/scipy/pandas/cobra
bash thesis_protocols/engine/build_engine.sh unified       # builds the PhysiCell objects once and the unified engine -> thesis_protocols/build/native_unified
python3 thesis_protocols/tools/run_arm.py hc C3_s3_k15 --steps 30        # smoke test (steps are optional; omit for the whole arm)
python3 thesis_protocols/tools/verify_arm.py hc C3_s3_k15                # must end with REPRODUCED
python3 thesis_protocols/tools/run_arm.py sx sx_r075_E100                # a whole tumour-focus arm (600 steps, ~15 min with warm-start cache)
python3 thesis_protocols/tools/focus_serine.py sx sx_r075_E100           # headline: focus serine, next to the value in SCORES_SX.json
python3 thesis_protocols/tools/run_arm.py aqd aqd049_dual083_perf2 --steps 5   # Space of Disse monolithic O2 + dual portal-arterial inlet
python3 thesis_protocols/tools/verify_arm.py aqd aqd049_dual083_perf2          # must end with REPRODUCED
```
Outputs go to `thesis_protocols/work/<protocol>/out/<arm>/` (git-ignored). `run_arm.py` exits 0 also when the engine rejects a step (exit 42): a rejection is a **result**
(`rejection.json`), never repaired. The engine is single-threaded, so two arms can run in parallel on two cores.

## What is in the box

| Path | Content |
|---|---|
| `engine/unified/` | **THE single unified engine** (`main_unified.cpp`, `joint_nr.h`, `vascular_aq.h`, `tumor_lp.h`, `cache_kt.h`, plus `mcf7_base.lp.txt` and isogenic `tumor_phgdh_{wt,ko,wt_freelac}.lp.txt`). Runs **all 19 protocols (128 arms)** — including `aq`, `aqd`, `nr`, `pz`, and `tb` — via optional XML attributes (defaults preserve legacy `t3` behaviour) with warm-start `TumorLP` caching (`5.25×` tumour speedup). `bash engine/build_engine.sh unified` builds it. |
| `engine/<t3,aq,t2,hb,kt,ts2>/` | historical versions of the engine kept **only as provenance**; you do not need them. `engine/ORIGINAL_SHA256.json` holds their original hashes. |
| `protocols/<name>/inputs/<arm>/` | `control.xml.gz` (+ `cells.csv.gz`) of every arm, with placeholders instead of machine paths. |
| `protocols/<name>/reference/<arm>/` | `ledger.csv.gz`, `kinetic.csv`, `summary.json` (and `rejection.json` when the engine rejected a step) **of our original runs**. |
| `protocols/<name>/PROTOCOL_*.md`, `RESULTADOS_PT.md`, `SCORES_*.json` | protocol with the predictions registered before the run, results report, scores. `records/` has the registration records. `as_executed/` has our analysis and input-builder scripts **as they ran** (they read our folder layout; they are for reading, not for running here). |
| `tools/` | `materialize.py`, `run_arm.py`, `verify_arm.py`, `focus_serine.py`, `replica.py` (offline transport replica used for pre-flight), `aq_headline.py` (headline numbers of protocol `aq`: the 41-voxel core serine, which `focus_serine.py` does not compute). |
| `protocols.json` | protocol → engine (`t3` for all but `aq`, which has its own engine `aq`), `original_engine` (the version that first ran it), arms, source folder. |
| `verification/` | the portability protocol PK, the engine-unification protocol UN and the protocol PKAQ that added `aq` (predictions registered before the runs) and their reports, in Portuguese. |

Not in the box: raw run outputs (`states.f64.gz`, `fluxes.f64.gz`, ~1.2 GB per arm; regenerate them), BioFVM/core/modules (they are in the repository root and are **not** modified), and
the registration helper of our machine (`register_scope.py` points to a local tool).

### Which protocol supports which statement of the article
| Statement | Protocols (engine of the original run; all rerun with `t3`) |
|---|---|
| Enzyme zonation redistributes flux and leaves organ glucose unchanged (by design: capacity conserved); the mismatch costs about 1% | `hc` (t3) |
| Urea: a uniform task is rejected at high load, a periportal ASS1 profile sustains it, the NAGS profile fails only at the per-host budget | `nh` (ts2), `zu` (ts2), `nu` (ts2), `ap` (kt), `kt` (kt) |
| Oxygen never limits; the corrected haematocrit changes only the O2 fields | `hb` (hb), `hbf` (hb) |
| Focus serine: avascular focus, vessel versus hosts, 92% from losing the exporting hepatocytes | `t2` (t2), `t3`, `t4`, `t5` (t3) |
| Export capacity × focus size; focus position | `sx`, `pf` (t3) |
| The implicit aqueous fraction of 1.0 does not move the focus serine (less than 5 parts per million at 0.5 and 0.2), but it does move oxygen | `aq` (aq) |
| Monolithic implicit O₂ eliminates gw bypass (`0` drained voxels at Space of Disse φ = 0.049, 220× smaller O₂ drift); dual portal–arterial O₂ (`S_in ∈ [0.750, 0.889]`) brings PC pO₂ to 31.2–39.6 mmHg with zero serine/metabolic shift | `aqd` (aqd) |
| Enterohepatic urea recycling (`r = 0.30`) cancels identically on focus serine (`Δ = 6.7e-16`, O₂ cost `0.928 mol/mol`); endogenous saturable export reveals human urea zonation regime flip `ASS1 (16.27 µM) > UNI (14.11) > K (12.8) > CPS1 (12.00)` | `nr` (nr) |
| Co-moving 244 µm paracrine halo removes the `pf` static-halo confounder: `ASS1` unlocks a unique pericentral niche (`14.66 µM > K`, `PC/PP = 1.44×`) while `CPS1` collapses and inverts it (`PC/PP = 0.99×`; pure interaction `1.449×`) | `pz` (pz) |
| Isogenic `PHGDH-KO` arrests at `0%` without induction, is rescued to `56.7%` WT by pericentral `ASS1`, suffers `−21.6%` staged self-starvation (`r = 70 → 150 µm`, invariant across ±30% Ser/biomass), and is rescued to `90.8%` by normal `d98` diet; free-lactate L1 yields `63.5%` of Grimes 2014 DLD1 OCR | `tb` (tb) |

## How to compare
`verify_arm.py` compares your `ledger.csv` and `kinetic.csv` with the reference on the steps both runs have (so a `--steps N` smoke test is compared with the same prefix of the full reference):
physical columns within 1e-9 relative (the tolerance of `make quick` of this project), and the two mass-balance certificate columns only required to stay below 1e-9 pmol, because they are
floating-point noise of order 1e-13. `--strict` asks for 1e-12 on every column, which is expected only on the same CPU family and compiler: the engine is built with `-march=native`,
and different CPUs can change the last bits. For the tumour-focus protocols `focus_serine.py` recomputes the headline number (mean serine over the arm's **own** focus voxels at the last step, in µM)
from `states.f64.gz` and prints the value in `SCORES_*.json`.
**Rejections:** if your run is rejected, the reference must have been rejected after the same number of accepted steps (`commits` in `rejection.json`), with the same kind and failed voxel
(`--strict`: every field). A `--steps N` run of an arm whose reference is rejected later is compared on its prefix only.

## One engine
The model is one: same 225-reaction host network, mesh, transport and 3,000 hosts in every protocol. The protocols were run over two weeks, and each new feature was added to the engine as an
**optional** XML element or attribute (`ts2` → `kt`: `<kinetic_exchange>`; → `hb`: `o2_buffer_flow`; → `t2`: `<tumor_network>`, `wall_off`, `hosts`, `occupied`; → `t3`: `o2_forced_mmol_gDW_h`).
When the element is absent, the default gives back the older expression. So the newest engine, `t3`, should run the older inputs with the same floating-point operations in the same order.
Protocol UN (2026-12-17, predictions registered before the runs) tested this. It reran with `t3` **all 64 arms first run with `ts2`, `kt`, `hb` and `t2`**:
* **14 arms complete:** `t2/fel_avas_r150` (600 steps, tumour network from step 200), `hbf/S_Ex_hb` (400 steps, kinetic exchange); two rejections after 53 and 81 accepted steps; four rejections at step 0; six 20-step `PAR20` arms.
* **50 arms on their first 10 steps.**

Every compared output was **bit-identical**: `ledger.csv`, `kinetic.csv` and `tumor_network.csv` as text; the decompressed `states`, `fluxes`, `vessel` and `tumor_fluxes` streams against our original runs (12.0 GB); every field of `rejection.json`
and `summary.json`. The focus serine of the avascular 150 µm arm came out as 12.097783687609283 µM, the same digits as in `SCORES_T2.json`. That is why `protocols.json` now says `t3` for every protocol
except `aq` and keeps the historical version in `original_engine`.

**`aq` is the one exception.** It is not an older version of `t3` but a variant of it: the extracellular volume of a voxel, which `t3` fixes at 0.008 nL (aqueous fraction 1.0), becomes 0.008 nL × `aqueous_fraction`, in the seven places where an amount is converted into a concentration and in the two transport objects. It was generated from the sources of `engine/t3/` by asserted text substitutions (`protocols/aq/as_executed/patch_engine.py`) and shares `tumor_lp.h` and `cache_kt.h` with `t3` byte for byte. Without the attribute it is the same program as `t3`; protocol AQ (AQ-0) checked 12 output files byte for byte, and protocol PKAQ repeated the check from this package (see *Verification status*).

## Verification status (what we did and did not check)
Checked on 2026-12-16 and 2026-12-17 (protocols PK, portability, and UN, one engine) and, for the `aq` protocol added later, on 2026-12-28 (protocol PKAQ), on Ubuntu 24.04 (WSL2) with g++ 13.3.0, with predictions fixed before the runs. The protocols and full reports, in Portuguese, are in `verification/`; the summary is here.

**What we verified**
* **Sources.** In all five engine versions only the absolute `#include` lines changed (5–6 lines each); every other line is identical to the original.
* **Engine `t3`, own protocols (HC, T3, T4, T5, SX, PF).** Rebuilt from this package with `bash engine/build_engine.sh t3`. It reproduces our original runs **exactly**: 212 steps of `sx/sx_r075_E100` (the tumour enters at step 200) and 30 steps of `hc/C3_s3_k15`
  gave a difference of 0 in every column of `ledger.csv` and `kinetic.csv` and in the full state block of the last step. The path a user follows (`build_engine.sh t3` → `run_arm.py hc C3_s3_k15 --steps 30` → `verify_arm.py`) ends in `REPRODUCED` (128 s for the run).
* **Engine `t3`, the other 8 protocols (zu, nu, nh, kt, ap, hb, hbf, t2).** See *One engine*: 64 of 64 arms bit-identical (14 complete, 50 on 10 steps). The build is deterministic on our machine (same sha256 twice).
* **Inputs.** All 93 packaged inputs of the 14 older protocols, and the 6 input files of `aq` (4 `control.xml`, 2 `cells.csv`), materialised with our original paths, give back our original files byte for byte.
* **Engine `aq` and its 4 arms (protocol PKAQ, 2026-12-28).** `bash engine/build_engine.sh aq` builds a binary whose sha256 is identical to our sealed `native_aq`. With no `aqueous_fraction` attribute it reproduces `hc/C3_s3_k15` (30 steps, `--strict`) with a difference of 0, so it is `t3` in that case. All four arms (`aq050_perf2`, `aq050_pnh2`, `aq020_perf2`, `aq020_pnh2`) were rerun **at full length (600 steps)**:
  `verify_arm.py` (default tolerance and `--strict`) ends in `REPRODUCED` for each, with a difference of 0 in 15 000 ledger rows and 600 kinetic rows, and `tools/aq_headline.py` gives back the sealed `serina41_uM` of each with a difference of 0 (17.384, 10.757, 17.384, 10.757 µM). `aq_headline.py` needs scipy (it imports `tools/replica.py`); with a Python lacking scipy it stops with `ModuleNotFoundError`.
  This shows the package rebuilds and reproduces our results; it does not validate the model. The serine of the core is the same at fractions 0.5 and 0.2 for each hosts condition (17.3843 µM with the focus hosts kept, 10.7567 µM without them), which is the sealed result: serine does not depend on the aqueous fraction, oxygen does.
* **Privacy.** No local paths or e-mail addresses anywhere in this folder (scan includes the contents of the `.gz` files); 19 of our scripts that point to a local registration tool were left out (18 earlier, plus `register_scope.py` of `aq`). In `protocols/aq/records/protocol.json` the names of two external reviewers were removed from two sentences, leaving only the date and the comment number.
* **Integrity.** Building and checking the package changed no file of our source folders and no tracked file of the repository.
* **Two defects found by protocol UN and fixed (2026-12-17).** (1) `engine/build_engine.sh` had lost its executable bit, so `run_arm.py` would have failed with *Permission denied*. It is now called through `bash` everywhere.
  (2) `verify_arm.py` read rejection fields that the engine does not write. It would have accepted a run rejected at the wrong step, and rejected a valid `--steps N` run of an arm rejected later. Both cases were tested before and after the fix.

**What we could not verify**
* **Other systems.** We ran everything on Ubuntu 24.04 (WSL2). Google Colab is no longer a supported route (removed 2026-12-17); macOS and native Windows are not tested.
* **Full length of most arms.** Of the 93 arms of the 14 older protocols, 4 were rerun at full length (600, 400, and two rejections at steps 53 and 81), plus the 20-step and step-0 arms. The rest were rerun on prefixes of 10, 30 or 212 steps. The 4 arms of `aq` were all rerun at full length (see above), so 8 of the 97 arms have been run to the end.
  The tumour path of the `t2` arms was exercised only in `fel_avas_r150`.
* **Other CPUs.** We tested on one machine. The compiled binary of every engine is **not** bit-identical to our original: the system g++ was updated between our original build and this one (`13.3.0-6ubuntu2~24.04.1` → `~24.04.2`), and the `.comment` section holding the compiler identification is the only structural difference. Outputs were still identical.
  On a different CPU or compiler expect agreement near 1e-9 (the default tolerance of `verify_arm.py`), not bit-identity.
* **Size.** The package is 43.2 MB (largest file 1.1 MB); our own registered comfort bound for the older package was 40 MB, so that prediction was reported as failed, and adding `aq` grew it by 2.4 MB (bound for PKAQ: 5 MB). GitHub's limit is 100 MB per file.

## Known limits
* **Exploratory.** Parameters such as the inherited transport conductances (3.504 nL/min) are not measured; see `../docs/` and each protocol.
* **Time and disk.** An arm of 400–600 steps needs 30–80 min on one core of our machine and ~1.2 GB.
* **Cross-machine bits.** Same code, different CPU or compiler: expect agreement to ~1e-9, not bit-identity.
* **Inputs are frozen files.** The scripts that generated them (`as_executed/`) depend on our folder layout; the packaged `control.xml.gz` are the ground truth for reproduction.

## Citation and licence
Built on PhysiCell (BSD-3; see the licences in the repository root) and HepatoNet1 (Gille et al., Mol Syst Biol 2010). Please cite PhysiCell (Ghaffarizadeh et al., PLoS Comput Biol 2018).
