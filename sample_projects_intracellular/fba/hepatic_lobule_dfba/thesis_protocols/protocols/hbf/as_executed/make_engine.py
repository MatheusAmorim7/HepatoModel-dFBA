#!/usr/bin/env python3
"""native_hb = native_kt + UM patch textual: o O2 passa a ter beta separado para o FLUXO (o2_buffer_flow, padrao = o2_buffer).
Armazenamento no vaso, pool local e livro-razao continuam com o2_buffer. Ancora afirmada unica. Compila com build.sh (receita do KT/AP)."""
import hashlib, subprocess
from pathlib import Path
HERE = Path(__file__).resolve().parent
src = (HERE / "main_kt.cpp").read_text()
A = 'SerialTransport transport_o2(dt,ge,gw,plasma/SerialTransport::SECT*(1+beta),Vnode*(1+beta),node_map);'
B = 'const double betaF=item.attribute("o2_buffer_flow").as_double(beta);need(betaF>=0,"O2_flow_buffer");SerialTransport transport_o2(dt,ge,gw,plasma/SerialTransport::SECT*(1+betaF),Vnode*(1+beta),node_map);'
assert src.count(A) == 1
(HERE / "main_hb.cpp").write_text(src.replace(A, B))
r = subprocess.run(["bash", str(HERE / "build.sh"), str(HERE / "main_hb.cpp"), str(HERE / "native_hb")], capture_output=True, text=True)
print("build rc", r.returncode, r.stderr[-500:]); assert r.returncode == 0
for f in ("native_kt", "native_hb", "main_kt.cpp", "main_hb.cpp"): print(f, hashlib.sha256((HERE / f).read_bytes()).hexdigest()[:16])
