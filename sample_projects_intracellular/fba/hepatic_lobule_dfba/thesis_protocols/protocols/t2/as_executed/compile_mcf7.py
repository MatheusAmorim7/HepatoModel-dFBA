#!/usr/bin/env python3
"""Compila a rede MCF7 (Zielinski 2017, versao 'from source' ba51cc0f, copiada do protocolo TO) para texto simples lido pelo motor:
linha 1: n m; n linhas 'id lb ub'; linha 'nnz'; nnz linhas 'i j s' (metabolito i, reacao j). Nenhum limite e alterado aqui."""
import hashlib, warnings
from pathlib import Path
import cobra
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "lobule_tumor_o2_design_2026_12_10/models/MCF7_Zielinski_2017_core_source_ba51cc0f.sbml"
assert hashlib.sha256(SRC.read_bytes()).hexdigest().startswith("67bf11b9")
m = cobra.io.read_sbml_model(str(SRC)); mets = {x.id: i for i, x in enumerate(m.metabolites)}
lines = [f"{len(m.reactions)} {len(m.metabolites)}"] + [f"R_{r.id} {r.lower_bound!r} {r.upper_bound!r}" for r in m.reactions]
trip = [(mets[x.id], j, c) for j, r in enumerate(m.reactions) for x, c in r.metabolites.items()]
lines += [str(len(trip))] + [f"{i} {j} {c!r}" for i, j, c in trip]
(HERE / "mcf7_base.lp.txt").write_text("\n".join(lines) + "\n"); print(len(m.reactions), len(m.metabolites), len(trip))
