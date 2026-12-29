#!/usr/bin/env python3
"""Scores AQ-0..AQ-5 of PROTOCOL_AQ.md and writes SCORES_AQ.json.

Concentrations are amount / (0.008 nL * aqueous_fraction): the whole point of the protocol is that the
divisor changes, so the reference VOX of replica.py is multiplied by the arm's fraction.
The fraction-1.0 numbers are read from the sealed SCORES_T5.json and are NOT recomputed.
"""
import gzip, hashlib, json, re, sys
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
NB = HERE.parent
T2, T5 = NB / "lobule_tumor_network_2026_12_10", NB / "lobule_tumor_t5_2026_12_11"
sys.path.insert(0, str(HERE))
from replica import read_case, VOX, N  # VOX = .008 nL, the full voxel

META = json.load(open(HERE / "inputs/arms.json"))
REF = json.load(open(T5 / "SCORES_T5.json"))["bracos"]
F = read_case(HERE / "inputs/aq050_perf2/control.xml")["fields"]
NF = len(F); fo, fs = F.index("oxygen"), F.index("serine"); BLK = 3 * N * NF * 8
K_UM = 12.8  # Ganguly et al. 2026, ED Fig. 3h


def tvox(xml):
    b = re.search(r"<tumor_network [^>]*>(.*?)</tumor_network>", Path(xml).read_text(), re.S).group(1)
    return [int(v) for v in re.findall(r'<voxel id="(\d+)"', b)]


F41 = tvox(T2 / "inputs/fel_perf_r075/control.xml")  # the same 41 focus voxels T5 reports on


def status(d):
    if (d / "rejection.json").exists():
        return dict(status="rejected", **json.load(open(d / "rejection.json")))
    if (d / "summary.json").exists():
        return dict(status="accepted", steps=json.load(open(d / "summary.json"))["accepted_steps"])
    return dict(status="not_executed")


def summ(run, xml, phi):
    n = json.load(open(run / "summary.json"))["accepted_steps"]
    with gzip.open(run / "states.f64.gz") as f:
        f.seek((n - 1) * BLK)
        b = np.frombuffer(f.read(BLK), "<f8").reshape(3, N, NF)[1]
    tv = tvox(xml); v = VOX * phi
    return dict(O2_media_uM=float(1e3 * b[tv, fo].mean() / v), O2_min_uM=float(1e3 * b[tv, fo].min() / v),
                serina41_uM=float(1e3 * b[F41, fs].mean() / v), serina41_pmol=float(b[F41, fs].sum()),
                O2_foco_pmol=float(b[tv, fo].sum()))


S, R = {}, {}
for a, m in META.items():
    d = HERE / "runs" / a
    R[a] = dict(status(d), aqueous_fraction=m["aqueous_fraction"], referencia_phi1_uM=m["referencia_phi1_uM"])
    if R[a]["status"] == "accepted":
        R[a].update(summ(d, HERE / "inputs" / a / "control.xml", m["aqueous_fraction"]))
        R[a]["ledger_max_pmol"] = float(pd.read_csv(d / "ledger.csv").ledger_error_pmol.abs().max())
S["bracos"] = R

# fraction-1.0 references, from the sealed T5 scores
P1 = {"perf2": REF["kin_perf2_r150"]["serina41_uM"], "pnh2": REF["kin_pnh2_r150"]["serina41_uM"]}
H2_REF = P1["perf2"] - P1["pnh2"]

# ---- AQ-0 engine equivalence at fraction 1.0
par = json.load(open(HERE / "PARITY_AQ0.json"))
S["AQ-0"] = dict(arquivos=len(par["numeric_files"]), todos_identicos=par["all_identical"], passa=bool(par["all_identical"]))

# ---- AQ-1 the steady state should not move (fraction 0.50)
rel = {}
for short in ("perf2", "pnh2"):
    a = f"aq050_{short}"
    rel[a] = (R[a]["serina41_uM"] / P1[short] - 1) if R[a].get("status") == "accepted" else None
S["AQ-1"] = dict(referencia_phi1_uM=P1, relativo=rel, criterio="abs < 0.05",
                 passa=all(v is not None and abs(v) < .05 for v in rel.values()))

# ---- AQ-2 the conclusion should survive (fraction 0.50)
if all(R[f"aq050_{s}"].get("status") == "accepted" for s in ("perf2", "pnh2")):
    p, q = R["aq050_perf2"]["serina41_uM"], R["aq050_pnh2"]["serina41_uM"]
    h2 = p - q
    S["AQ-2"] = dict(H2_phi050=h2, H2_phi1=H2_REF, relativo=h2 / H2_REF - 1, K_uM=K_UM,
                     perf_acima_de_K=p > K_UM, pnh_abaixo_de_K=q < K_UM,
                     veredicto_phi1=dict(perf_acima=P1["perf2"] > K_UM, pnh_abaixo=P1["pnh2"] < K_UM),
                     passa=abs(h2 / H2_REF - 1) < .05 and p > K_UM and q < K_UM)
else:
    S["AQ-2"] = dict(passa=False, motivo="um dos bracos de phi=0.50 nao foi aceito")

# ---- AQ-3 the implementation does what it says
# Registered criterion: the serine AMOUNT held by the 41 focus voxels at the last step falls by 2.00 +/- 10%.
# The amount at fraction 1.0 is read from the sealed T5 run (read-only); the AQ arm amount from its own states.
# (Before the scores existed, a first draft of this block derived the ratio from concentrations, which would
# have duplicated AQ-1; it was replaced by the direct amount ratio below.)
T5RUN = T5 / "runs"
if R["aq050_perf2"].get("status") == "accepted":
    ref_pmol = summ(T5RUN / "kin_perf2_r150", T5 / "inputs/kin_perf2_r150/control.xml", 1.0)["serina41_pmol"]
    r = ref_pmol / R["aq050_perf2"]["serina41_pmol"]
    S["AQ-3"] = dict(serina41_pmol_phi1=ref_pmol, serina41_pmol_phi050=R["aq050_perf2"]["serina41_pmol"],
                     razao_quantidade=r, criterio="2.00 +/- 10%", passa=1.8 <= r <= 2.2)
    if R["aq020_perf2"].get("status") == "accepted":
        S["AQ-3"]["razao_quantidade_phi020_informativa"] = ref_pmol / R["aq020_perf2"]["serina41_pmol"]
else:
    S["AQ-3"] = dict(passa=False, motivo="braco nao aceito")

# ---- AQ-4 fraction 0.20 was predicted to be rejected before step 200
a = "aq020_perf2"
rej = R[a].get("status") == "rejected"
step = R[a].get("commits") if rej else R[a].get("steps")
S["AQ-4"] = dict(previsao="rejeitado antes do passo 200", status=R[a].get("status"), passos=step,
                 passa=bool(rej and (step or 10 ** 9) < 200),
                 campo_limitante=R[a].get("kind"))
if not S["AQ-4"]["passa"] and R[a].get("status") == "accepted":
    # the prediction failed: score AQ-1/AQ-2 for 0.20 as well, as the protocol requires
    ex = {}
    for short in ("perf2", "pnh2"):
        b = f"aq020_{short}"
        if R[b].get("status") == "accepted":
            ex[b] = dict(serina41_uM=R[b]["serina41_uM"], relativo=R[b]["serina41_uM"] / P1[short] - 1)
    if len(ex) == 2:
        p, q = ex["aq020_perf2"]["serina41_uM"], ex["aq020_pnh2"]["serina41_uM"]
        ex["H2_phi020"] = p - q; ex["H2_relativo"] = (p - q) / H2_REF - 1
        ex["perf_acima_de_K"] = p > K_UM; ex["pnh_abaixo_de_K"] = q < K_UM
    S["AQ-4"]["extensao_phi020"] = ex

# ---- AQ-5 no repair, ever
led = {a: R[a].get("ledger_max_pmol") for a in META if R[a].get("status") == "accepted"}
S["AQ-5"] = dict(ledger=led, rejeitados={a: R[a]["status"] for a in META if R[a].get("status") == "rejected"},
                 passa=bool(led) and all(x is not None and x <= 1e-9 for x in led.values()))

# ---- OBSERVATION NOT REGISTERED (found after the perf2 arms finished): oxygen is not invariant to the fraction.
# Scored as an observation, not as a prediction. Mechanism: when a step's demand exceeds what a voxel holds,
# the engine sets the tissue to zero and draws the deficit from the voxel's blood node (local_pool=1, mass-conserving,
# no repair), which bypasses the wall conductance. Counted from slice 2 (after the LP) of the last step.
K_NODES, SEG = 48, 8
VB = NF * K_NODES * 8


def last_block(path, size):
    with gzip.open(path) as f:  # streamed: never hold the whole file (the machine has 3.8 GB and two runs may be live)
        n = 0; last = None
        while True:
            b = f.read(size)
            if len(b) < size:
                break
            last = b; n += 1
    return n, last


def o2_obs(run, xml, phi):
    n = json.load(open(run / "summary.json"))["accepted_steps"]
    with gzip.open(run / "states.f64.gz") as f:
        f.seek((n - 1) * BLK); b = np.frombuffer(f.read(BLK), "<f8").reshape(3, N, NF)
    v = VOX * phi; tv = tvox(xml)
    used = b[1] != b[2]
    nv, vb = last_block(run / "vessel.f64.gz", VB)
    ves = np.frombuffer(vb, "<f8").reshape(NF, K_NODES)
    led = pd.read_csv(run / "ledger.csv"); o = led[led.field == "oxygen"].set_index("step")
    return dict(voxels_drenados_O2=int(((b[2][:, fo] <= 0) & used[:, fo]).sum()),
                voxels_drenados_serina=int(((b[2][:, fs] <= 0) & used[:, fs]).sum()),
                voxels_ocupados=1884, lbp=json.load(open(run / "lbp.json")),
                O2_tecido_media_uM=float(1e3 * b[1][:, fo].mean() / v), O2_tecido_min_uM=float(1e3 * b[1][:, fo].min() / v),
                O2_foco_uM=float(1e3 * b[1][tv, fo].mean() / v),
                O2_sangue_segmentos_uM=[float(x) for x in 1e3 * ves[fo].reshape(6, SEG).mean(0)],
                serina_sangue_segmentos_uM=[float(x) for x in 1e3 * ves[fs].reshape(6, SEG).mean(0)],
                O2_consumo_pmol_passo=float(-o.loc[n - 1, "metabolic_delta_pmol"]),
                O2_saida_pmol_passo=float(o.loc[n - 1, "outgoing_pmol"]))


OBS = {}
for short in ("perf2", "pnh2"):
    OBS[f"phi1_{short}"] = o2_obs(T5RUN / f"kin_{short}_r150", T5 / f"inputs/kin_{short}_r150/control.xml", 1.0)
    for tag, phi in (("050", .5), ("020", .2)):
        a = f"aq{tag}_{short}"
        if R[a].get("status") == "accepted":
            OBS[a] = o2_obs(HERE / "runs" / a, HERE / "inputs" / a / "control.xml", phi)
for k, d in OBS.items():
    ref = OBS["phi1_" + k.split("_")[-1]]
    d["rel_vs_phi1"] = dict(
        O2_consumo=d["O2_consumo_pmol_passo"] / ref["O2_consumo_pmol_passo"] - 1,
        O2_saida=d["O2_saida_pmol_passo"] / ref["O2_saida_pmol_passo"] - 1,
        O2_foco=d["O2_foco_uM"] / ref["O2_foco_uM"] - 1,
        O2_tecido_media=d["O2_tecido_media_uM"] / ref["O2_tecido_media_uM"] - 1,
        O2_sangue_max=float(np.max(np.abs(np.array(d["O2_sangue_segmentos_uM"]) / np.array(ref["O2_sangue_segmentos_uM"]) - 1))),
        serina_sangue_max=float(np.max(np.abs(np.array(d["serina_sangue_segmentos_uM"]) / np.array(ref["serina_sangue_segmentos_uM"]) - 1))))

# continuous-time check: the wall gradient each voxel would need to carry its own O2 demand, dv / (dt * gw).
import cobra, logging
logging.getLogger("cobra").setLevel(logging.ERROR)
HOST = re.search(r'(/[^"<>]*host_atpm21\.6\.xml)', (HERE / "inputs/aq050_perf2/control.xml").read_text()).group(1)
jO2 = [r.id for r in cobra.io.read_sbml_model(HOST).reactions].index("EX_HC00017_s")
case = read_case(HERE / "inputs/aq050_perf2/control.xml"); FB = 3000 * 225 * 8
hv = pd.read_csv(T5RUN / "kin_perf2_r150/hosts.csv").voxel.values
nf, fb = last_block(T5RUN / "kin_perf2_r150/fluxes.f64.gz", FB)
fl = np.frombuffer(fb, "<f8").reshape(3000, 225)[:, jO2] * .12 * case["dt"] / 60
dv = np.zeros(N); np.add.at(dv, hv, -fl)
grad = 1e3 * dv / case["dt"] / case["gw"]
S["OBS_O2_nao_registrada"] = dict(
    bracos=OBS, nota="observacao feita depois dos bracos perf2; nao era previsao registrada",
    continuo=dict(demanda_voxel_pmol_passo_media=float(dv[dv > 0].mean()), demanda_voxel_pmol_passo_max=float(dv.max()),
                  gradiente_parede_necessario_uM_media=float(grad[dv > 0].mean()), gradiente_parede_necessario_uM_max=float(grad.max()),
                  O2_sangue_min_uM=float(min(min(d["O2_sangue_segmentos_uM"]) for d in OBS.values()))))

# ---- the two strings the reviewers' letter imports (build_report_v2.py). Every qualitative claim is asserted.
ser_rel = [abs(R[a]["serina41_uM"] / P1[a.split("_")[1]] - 1) for a in META if R[a].get("status") == "accepted"]
assert len(ser_rel) == 4, "the letter text assumes the four arms were accepted"
ppm = int(np.ceil(max(ser_rel) * 1e6))
assert ppm <= 100
assert S["AQ-2"]["perf_acima_de_K"] and S["AQ-2"]["pnh_abaixo_de_K"]
ex = S["AQ-4"]["extensao_phi020"]
assert ex["perf_acima_de_K"] and ex["pnh_abaixo_de_K"]
h2max = max(abs(S["AQ-2"]["relativo"]), abs(ex["H2_relativo"]))
assert h2max < 1e-3
O = OBS
cons = max(abs(O[a]["rel_vs_phi1"]["O2_consumo"]) for a in O if a.startswith("aq"))
outf = max(abs(O[a]["rel_vs_phi1"]["O2_saida"]) for a in O if a.startswith("aq"))
assert cons < 1e-3 and outf < 1e-2
fa, fb_ = O["aq050_perf2"]["rel_vs_phi1"]["O2_foco"], O["aq020_perf2"]["rel_vs_phi1"]["O2_foco"]
assert 0 < fa < fb_
n1, n05, n02 = (O[k]["voxels_drenados_O2"] for k in ("phi1_perf2", "aq050_perf2", "aq020_perf2"))
assert n02 == 1884 and 0 < n1 < n05 < n02
assert all(d["voxels_drenados_serina"] == 0 for d in O.values())
cont = S["OBS_O2_nao_registrada"]["continuo"]
assert cont["gradiente_parede_necessario_uM_max"] < cont["O2_sangue_min_uM"] / 3


def pct(x):
    return f"{100 * x:.1f}".rstrip("0").rstrip(".")


def pct_up(x):  # an upper bound in per cent, rounded UP to one significant figure (0.033% -> "0.04")
    import math
    v = 100 * x; e = math.floor(math.log10(v)); u = math.ceil(v / 10 ** e) * 10 ** e
    return f"{u:.{max(0, -e)}f}"


S["letter"] = dict(
    answer_1b=(
        "Not in our code, and checking it showed that we had never stated it. Every extracellular stock is held over the "
        "full 8,000 um3 voxel, so the implicit aqueous fraction is 1.0. With 1.59 hepatocytes per occupied voxel the cell "
        "fraction is about 0.50, and stereology puts the space of Disse at 4.9 per cent of rat liver parenchyma, the "
        "sinusoidal lumen (10.6 per cent) corresponding to our separate blood compartment (Blouin et al. 1977). Amounts "
        "and mass balances do not depend on this choice, but concentrations do, and they drive transport and both kinetic "
        "laws, so we tested it. Re-running the tumour-focus factorial with the aqueous volume at 0.5 and 0.2 of the voxel, "
        f"from the same initial concentrations, changed focus serine by less than {ppm} parts per million in all four arms; "
        "the hepatocyte effect, and its position relative to the 12.8 uM half-saturation constant of tumour serine uptake, "
        "are unchanged. Oxygen did move, for a numerical reason that is question 1."),
    question_1=(
        f"Oxygen did not share that invariance. Total uptake changed by less than {pct_up(cons)} per cent and "
        f"venous outflow by less than {pct_up(outf)} per cent, but tissue oxygen in the focus rose by {pct(fa)} and "
        f"{pct(fb_)} per cent at fractions 0.5 and 0.2. One 1.2 s step of hepatocyte demand is comparable to the oxygen a "
        f"voxel holds, so a step empties {n1} of the 1,884 occupied voxels at fraction 1.0, {n05} at 0.5 and all of them at "
        "0.2, and the remainder is drawn directly from the adjacent blood node; that rule conserves mass but bypasses the "
        "wall conductance. In continuous time no voxel would empty, since the wall needs at most "
        f"{cont['gradiente_parede_necessario_uM_max']:.0f} uM of gradient against blood above "
        f"{np.floor(cont['O2_sangue_min_uM']):.0f} uM. We had predicted that fraction 0.2 would make the model infeasible, "
        "and were wrong because we overlooked this rule. Serine never empties a voxel, which is why it is unaffected. We see "
        "two ways forward: keep fraction 1.0 and declare it, or take the fraction from histology, near 0.05, and sub-step "
        "oxygen transport so that no voxel empties within a step. Which would you choose, and is the space of Disse the right "
        "reference volume for a tissue compartment that excludes the sinusoid?"))

S["placar"] = f"{sum(S[f'AQ-{i}']['passa'] for i in range(6))}/6"
json.dump(S, open(HERE / "SCORES_AQ.json", "w"), indent=1, default=float)
for i in range(6):
    print(f"AQ-{i}", "PASSA" if S[f"AQ-{i}"]["passa"] else "FALHA")
print("placar", S["placar"])
for a in META:
    print(a, R[a].get("status"), R[a].get("steps", R[a].get("commits")), f"{R[a].get('serina41_uM', float('nan')):.4f} uM")
