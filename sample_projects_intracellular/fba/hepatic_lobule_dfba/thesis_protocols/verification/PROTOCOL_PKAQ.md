# Protocolo PKAQ — empacotar o protocolo AQ (fração aquosa) no pacote de reprodução

Data: 2026-12-28. Registrado ANTES de gerar qualquer arquivo do pacote e antes de qualquer execução de verificação.

## Por quê
O pacote público `thesis_protocols/` tem 14 protocolos e não tem o `aq` (fração aquosa do voxel, 2026-12-18). O relatório (seção 3.7, Tabela 4;
resumido, seção 3.6) e a pergunta (1) aos revisores dependem dele. O motor `t3` fixa o volume do voxel em 0,008 nL; a variante `aq` parametriza essa
constante, então o `aq` não é reproduzível só com o `t3`.

## Autorização (citada, sem inferir nada além disso)
- Pesquisador, 2026-12-28, em resposta à oferta "Completa: eu empacoto o `aq` no mesmo formato dos outros 14 (protocolo, resultados, SCORES,
  `as_executed/`, `records/`, `inputs/`, mais a entrada do motor e a linha no README), com verificação de que o braço reproduz": **"Quero completa"**.
- Pesquisador, 2026-12-28: **"quero encaminhar o modelo completamente atualizado ao github"**.
- Não há ID de sessão de backend, aprovação formal de estágio nem GATE do plugin para esta tarefa. Ela NÃO foi registrada no estado do plugin
  (`state.py`), de propósito: é empacotamento de resultados já selados, não etapa científica. Nenhum registro foi fabricado.

## Escopo
Dentro: (1) criar `thesis_protocols/protocols/aq/` e `thesis_protocols/engine/aq/` no mesmo formato dos outros; (2) acrescentar a entrada `aq` em `protocols.json`
e em `engine/ORIGINAL_SHA256.json`; (3) ajustar `README.md` e os comentários de `engine/build_engine.sh` nos pontos que passam a ser falsos (contagens, lista de motores);
(4) uma ferramenta nova `tools/aq_headline.py`; (5) `verification/PROTOCOL_PKAQ.md` e `RESULTADOS_PKAQ_PT.md`; (6) reexecutar os 4 braços do AQ com o motor EMPACOTADO
e compará-los com as referências seladas.
Fora: qualquer execução científica nova; ajustar a fração, E, P, dt ou passos; qualquer reparo; alterar a pasta selada `notebooks/lobule_aqueous_fraction_2026_12_18`;
alterar BioFVM/, core/, modules/ ou `src/` do projeto; alterar os 14 protocolos e os 5 motores já empacotados (t3, ts2, hb, kt, t2); reexecutar `make_package.py` (ele reescreveria o
pacote inteiro e desfaria as correções do protocolo UN); alegar calibração ou validação; `git push` (o usuário envia).

## Previsões (denominador e população escritos junto)
| ID | Previsão | Denominador |
|---|---|---|
| PQ1 | Ida e volta: `control.xml.gz`/`cells.csv.gz` empacotados, materializados com os caminhos originais, devolvem os arquivos originais byte a byte | 6 arquivos (4 `control.xml` + 2 `cells.csv`); prevejo 6/6 |
| PQ2 | Fontes: os 5 arquivos de `engine/aq/` são idênticos aos da pasta selada; e `patch_engine.py`, rodado contra o `t3` EMPACOTADO, regenera `main_aq.cpp` e `vascular_aq.h` idênticos aos selados | 5 cópias + 2 regenerações = 7 comparações; prevejo 7/7 |
| PQ3 | `bash engine/build_engine.sh aq` compila (rc 0) com a receita do pacote | 1 compilação |
| PQ4 | Equivalência na fração 1,0, na forma empacotada: o motor `aq` rodando a entrada `hc/C3_s3_k15` (sem o atributo `aqueous_fraction`) por 30 passos reproduz a referência do `hc` com `verify_arm.py --strict` | 750 linhas de `ledger.csv` + todas as de `kinetic.csv`; prevejo diferença 0 |
| PQ5 | `run_arm.py aq aq050_pnh2 --steps 30` + `verify_arm.py --strict` terminam em `REPRODUCED` (observação: o tumor só entra no passo 200, então este teste NÃO exercita o tumor) | 1 braço, prefixo de 30 passos |
| PQ6 | Comprimento total: os 4 braços (600 passos) passam em `verify_arm.py` com a tolerância padrão (1e-9) e também com `--strict`; nenhum é rejeitado (nenhum foi rejeitado na referência) | 4 braços; prevejo 4/4 e 4/4 |
| PQ7 | `tools/aq_headline.py` recalcula `serina41_uM` de cada braço e concorda com `SCORES_AQ.json` a ≤1e-9 relativo | 4 braços; prevejo 4/4 |
| PQ8 | Privacidade: 0 ocorrências de `<caminho-local-do-autor>` e de endereços de e-mail em todo arquivo novo ou alterado do pacote, inclusive o conteúdo descomprimido dos `.gz` | todos os arquivos novos/alterados |
| PQ9 | Integridade: (a) todo arquivo da pasta selada do AQ idêntico antes e depois; (b) as 14 entradas antigas de `protocols.json` e as 5 de `ORIGINAL_SHA256.json` idênticas (JSON); (c) os arquivos dos 14 protocolos e dos 5 motores antigos idênticos byte a byte; (d) os únicos arquivos RASTREADOS modificados são `README.md`, `protocols.json`, `engine/ORIGINAL_SHA256.json`, `engine/build_engine.sh` | 4 verificações |
| PQ10 | Tamanho: o pacote cresce menos de 5 MB e nenhum arquivo novo passa de 2 MB | 1 soma + todos os arquivos novos |

Critérios: uma previsão que falha é relatada com o valor esperado e o obtido. Nenhum ajuste depois de ver o resultado. Se um braço não reproduzir, o resultado
é `DIFFERS` e é publicado como tal; a referência nunca é substituída pelo resultado novo.
Observação de método: antes de registrar PQ4/PQ6 conferi o denominador de `verify_arm.py` (25 linhas de ledger por passo) e que o núcleo de 41 voxels do AQ
vem de `t2/fel_perf_r075`, que já está no pacote.
