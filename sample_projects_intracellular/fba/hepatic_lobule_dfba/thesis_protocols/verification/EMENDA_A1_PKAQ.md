# Emenda A1 ao protocolo PKAQ — feita em 2026-12-28 ANTES de pontuar PQ9 e ANTES do fim das execuções de PQ6

Ao procurar no repositório textos rastreados que a entrada do `aq` tornaria falsos (`git grep` por "93 arms", "14 protocols", "all 14 protocols"), achei:

- `sample_projects_intracellular/fba/hepatic_lobule_dfba/README.md`, linhas 62, 64 e 93: dizem "14 protocols (93 scenario arms)", que o `./project` (motor `t3`) "runs all of them"
  e "the 14 thesis protocols". Com o `aq` são 15 protocolos e 97 braços, e o `t3` NÃO roda o `aq` corretamente: `main_t3.cpp` não lê `aqueous_fraction`
  (0 ocorrências; `main_aq.cpp` tem 2, e o `t3` fixa o volume do voxel em 0,008 nL em 7 pontos), então `run_arm.py aq <braço> --engine ./project` rodaria em silêncio com fração 1,0, e `verify_arm.py` acusaria `DIFFERS`.

Esse arquivo não estava no escopo registrado, e PQ9(d) previa 4 arquivos rastreados modificados. Correção do registro (a previsão era incompleta; não é um resultado que falhou):

- PQ9(d) passa a prever **5** arquivos rastreados modificados: `hepatic_lobule_dfba/README.md` (3 linhas), `thesis_protocols/README.md`, `protocols.json`,
  `engine/ORIGINAL_SHA256.json`, `engine/build_engine.sh`.
- As mudanças no README do projeto são só de contagem e do aviso sobre o `aq`; nenhum comando, caminho ou instrução de execução existente é alterado.
- Os registros históricos (`verification/PROTOCOL_PK.md`, `PROTOCOL_UN.md`, `RESULTADOS_PT.md`, `RESULTADOS_UN_PT.md`) que dizem "14 protocolos"/"93 braços" descrevem o que
  era verdade quando foram escritos e NÃO são alterados.
