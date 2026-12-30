# Protocolo UN — Emenda A1 (2026-12-17, depois da pontuação 7/7 e das edições da regra de decisão)

**Por quê.** A regra de decisão foi aplicada ao pacote:
- `protocols.json` com `engine = t3` e `original_engine`;
- `run_arm.py` chamando o build via `bash`;
- `chmod +x`;
- `verify_arm.py` corrigido (rejeição por `commits`/`kind`/`failed_voxel`);
- célula 3 do notebook via `bash`;
- README.

O protocolo UN rodou o motor por um driver próprio (`run_un.py`). Ainda **não** rodou o caminho que um usuário segue com o pacote **editado**.

**Execução (pasta `work_a1/` desta pasta; sequencial, nunca mais de 1 motor por vez):**
1. Conferir que não existe `thesis_protocols/build/`.
2. `python3 tools/run_arm.py nh U100_on --steps 5 --work <esta pasta>/work_a1`, **sem** `--engine`. Sem binário, isso dispara `bash build_engine.sh t3`
   (escreve `thesis_protocols/build/native_t3`, pasta ignorada pelo Git). É um protocolo que originalmente rodava com `ts2`.
3. `python3 tools/run_arm.py t2 fel_avas_r150 --steps 5 --work <esta pasta>/work_a1`: braço originalmente do `t2`, com `cells.csv` e `@ENGINE@` agora
   resolvido para `engine/t3`.
4. `python3 tools/verify_arm.py` nos dois.
5. Apagar `thesis_protocols/build/` (o pacote volta a não ter binário, como antes).

**Previsões (antes da execução):**
- **A1-1.** O build automático termina com rc 0, e o binário tem sha256 `ac0f4bcdefb334492593537357cd545f0a867cb79dfcb368f019406b8c1cb4d2`.
- **A1-2.** Os dois `run_arm.py` saem com rc 0 e os dois `verify_arm.py` terminam em `REPRODUCED`. Nos 5 passos, o ledger é idêntico ao texto da referência.
- **A1-3.** Ao final, a lista de arquivos do pacote é a de antes da A1. Nenhum `__pycache__` ou `build/` sobra.

Fora do escopo: o mesmo do protocolo UN. Nenhuma operação de Git.
