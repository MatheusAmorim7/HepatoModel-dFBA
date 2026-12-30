# Protocol AQ: does the focus serine result depend on the extracellular aqueous fraction?

Registered 2026-12-18, before the production runs. Exploratory. No calibration or validation claim.

## Why

The external reviewers (18-09-2026, comment 1b) asked whether a 20 um voxel around a 2,494 um3 hepatocyte
implies an extracellular microenvironment of 8,000 - 2,494 um3, that is cell_frac 0.2 / aqueous_frac 0.8.
It does not, in our code: the engine holds every extracellular stock over the **full** voxel volume,
0.008 nL, so the implicit aqueous fraction is 1.0. With 3,000 hepatocytes in 1,884 of the 2,500 voxels
(1.59 cells per occupied voxel) the geometric cell fraction is about 0.50, and liver histology puts the
extravascular extracellular space lower still.

Amounts of substance and the mass ledgers are unaffected, because the linear program works on amounts.
But the aqueous volume is the single conversion between amounts and concentrations, and concentration
enters the dynamics in three places: the blood-to-tissue and tissue-to-tissue transport, the host kinetic
serine exchange J = E - P*C, and the tumour Michaelis-Menten serine uptake with its measured K = 12.8 uM.
The headline of protocol T5 is a comparison against that very threshold, so the result has to be tested
against the fraction rather than asserted.

## Engine

`native_aq` = sealed `t3` plus one optional attribute, `<finite_resource_control aqueous_fraction="...">`,
default 1.0. It replaces the hard-coded 0.008 nL by VAQ = 0.008 * aqueous_fraction in all seven places where
the program converts between amounts and concentrations, and passes VAQ to the two SerialTransport objects
(the class already carried the voxel volume as a member). `patch_engine.py` performs the edits as asserted
text substitutions; `tumor_lp.h` and `cache_kt.h` stay byte-identical to the t3 copies. Nothing in BioFVM/,
core/, modules/ or the project src/ is touched.

Initial stocks are scaled by the same fraction, so that every arm **starts at the same concentrations** as
its T5 reference; what changes is the amount of substance a voxel holds at that concentration.

## Arms

Base: protocol T5 (kinetic serine law, focus radius 150 um, 2 tumour cells per voxel, no plasma serine,
600 steps, tumour from step 200, dt 0.02 min). Two of its four corners are reused:

| arm | T5 source | hepatocytes in the focus | aqueous fraction |
|---|---|---|---|
| `aq100_perf2` | `kin_perf2_r150` | yes | 1.0 (reference, already run and sealed in T5) |
| `aq100_pnh2` | `kin_pnh2_r150` | no (286 hosts not created, exclusion already authorised) | 1.0 (reference, idem) |
| `aq050_perf2` | `kin_perf2_r150` | yes | 0.50 |
| `aq050_pnh2` | `kin_pnh2_r150` | no (286 hosts not created) | 0.50 |
| `aq020_perf2` | `kin_perf2_r150` | yes | 0.20 |
| `aq020_pnh2` | `kin_pnh2_r150` | no (286 hosts not created) | 0.20 |

The two `aq100_*` arms are not re-run: their numbers come from the sealed `SCORES_T5.json`
(`serina41_uM` 17.384379519296484 with hepatocytes and 10.756773889482089 without), and the engine
equivalence at fraction 1.0 is what AQ-0 checks. `aq020_pnh2` is run only if `aq020_perf2` is accepted,
since a rejection makes the pair meaningless.

Excluded host counts are declared, as in T5: the `pnh` arms do not create the 286 hepatocytes of the focus.

## Predictions, fixed before the production runs

**AQ-0 (engine equivalence).** With `aqueous_fraction` absent or 1.0, `native_aq` reproduces `native_t3`
bit for bit. Criterion: on t5/kin_perf2_r150 over the first 10 steps, `states.f64.gz`, `fluxes.f64.gz`,
`tumor_fluxes.f64.gz`, `vessel.f64.gz`, `bounds.f64`, `ledger.csv`, `kinetic.csv`, `cadence.csv`,
`tumor_network.csv`, `hosts.csv`, `cache.json` and `lbp.json` are byte-identical; only wall-clock timings
and peak memory may differ. *Verified during the build, before this registration; recorded as AQ-0.*

**AQ-1 (the steady state should not move).** At fraction 0.50 the focus serine at the last step is within
5% of the fraction-1.0 reference, in both arms. Reasoning registered in advance: at steady state the voxel
balance is conductance-driven supply against uptake, and the aqueous volume multiplies only the dC/dt term,
so it cancels; what the fraction changes is the length of the transient and the amount stored.
Obtained < 5% in both arms = pass.

**AQ-2 (the conclusion should survive).** At fraction 0.50, (i) the host effect at fixed density,
H2 = serine(perf2) - serine(pnh2), is within 5% of 6.6276 uM; and (ii) the verdict against the measured
K = 12.8 uM is unchanged, that is the arm with hepatocytes stays above K and the arm without stays below.
Both = pass.

**AQ-3 (the implementation does what it says).** The total serine amount held by the 41 focus voxels at
the last step falls by a factor 2.00 +/- 10% from fraction 1.0 to 0.50, while the concentration does not
(AQ-1). This is close to definitional and is scored as an implementation check, not as a finding.

**AQ-4 (fraction 0.20 is at risk, and this is the point to report).** We predict `aq020_perf2` is
REJECTED, because shrinking the voxel buffer five-fold makes the per-step availability constraint bind:
a voxel holds about 4.9e-4 pmol of oxygen at fraction 1.0 and about 9.8e-5 pmol at 0.20, against a
per-step demand of roughly 2.1e-4 pmol for its 1.59 hepatocytes, so the step has to rely entirely on what
the wall delivers within the same step. Criterion: a rejection with exit code 42 before step 200, i.e.
before the tumour starts. If it is accepted instead, the prediction failed and AQ-1 and AQ-2 are scored
for 0.20 as well. If the rejection happens but on a field other than oxygen or glycerol, that part of the
reasoning is reported as wrong.

**AQ-5 (no repair, ever).** In every accepted arm the per-field global ledger stays below 1e-9 pmol and
the transport certificate holds; no stock, concentration or flux is repaired, no ATP demand relaxed and no
host removed during a run. A rejection is reported as a result, with its step and voxel.

## Out of scope

Tuning the fraction, E, P, cells per voxel, dt or the number of steps after seeing results; any repair;
ATP relaxation; removing hosts during a run; changing BioFVM/, core/, modules/ or the project src/;
re-running the sealed T5 arms; any calibration or validation claim; changing the project or the thesis
package; any Git operation; formal stage promotion.

## Reading

`analyze_aq.py` writes `SCORES_AQ.json` and the findings go to `RESULTADOS_PT.md`, including the failures.
The reviewers' letter is updated only after the scores exist.
