# Resultados do protocolo PKAQ — empacotar o protocolo AQ (2026-12-28)

Protocolo e emenda registrados antes da pontuação: `PROTOCOL_PKAQ.md` (sha256 do original `5cc35b61…89a0c`) e `EMENDA_A1_PKAQ.md`. Máquina: Ubuntu 24.04 (WSL2), g++ 13.3.0, 2 núcleos, 3,9 GB de RAM.
Isto mostra que o pacote reconstrói e reproduz os nossos resultados; **não** valida o modelo.

## Pontuação das previsões: 9 de 10

| # | Previsão | Resultado |
|---|---|---|
| PQ1 | Ida e volta dos 6 arquivos de entrada, byte a byte | **6/6, passa** |
| PQ2 | Fontes: 5 cópias idênticas + 2 regenerações por `patch_engine.py` sobre o `t3` empacotado | **7/7, passa** |
| PQ3 | `bash engine/build_engine.sh aq` compila | **passa, e melhor que o previsto**: rc 0 em 26 s e o sha256 do binário (`e7b179b9…b039c2`) é **idêntico** ao do `native_aq` selado |
| PQ4 | Motor `aq` sobre `hc/C3_s3_k15`, 30 passos, `--strict` | **passa**: diferença 0 em 750 linhas de ledger e 30 de cinética; REPRODUCED |
| PQ5 | `run_arm.py aq aq050_pnh2 --steps 30` + `verify_arm.py --strict` | **passa**: diferença 0; REPRODUCED. Ressalva: o tumor só entra no passo 200, então este teste não o exercita |
| PQ6 | Os 4 braços, 600 passos, tolerância padrão e `--strict`, nenhum rejeitado | **4/4 passa**: 15 000 linhas de ledger e 600 de cinética por braço, diferença 0,00 em todas |
| PQ7 | `aq_headline.py` recalcula `serina41_uM` ≤1e-9 contra `SCORES_AQ.json` | **4/4 passa**, diferença relativa 0; oxigênio também igual |
| PQ8 | Privacidade: 0 ocorrências | **FALHOU na primeira varredura: 41/42** (ver abaixo) |
| PQ9 | Integridade (4 verificações, com a emenda A1: 5 arquivos rastreados modificados) | **4/4 passa** |
| PQ10 | Crescimento < 5 MB e nenhum arquivo novo > 2 MB | **passa**: crescimento 2,41 MB; maior arquivo novo 0,42 MB |

### PQ8: o que falhou e como foi tratado
A única ocorrência estava no próprio `verification/PROTOCOL_PKAQ.md`, que cita o padrão de caminho local que a previsão PQ8 procura. Não era um caminho vazado, mas a previsão dizia 0 e o resultado foi 1, então fica registrada como falha.
Na cópia pública desse arquivo, o padrão foi trocado por `<caminho-local-do-autor>`; é a única diferença para o original (conferido por hash). O original registrado, com o sha256 acima, continua só na pasta local de trabalho.
A varredura foi repetida depois da troca (ver abaixo).

## Braços de 600 passos
| Braço | Fração aquosa | Hospedeiros no foco | `serina41_uM` | Diferença para o selado |
|---|---|---|---|---|
| `aq050_perf2` | 0,5 | mantidos | 17,3843 | 0 |
| `aq050_pnh2` | 0,5 | removidos | 10,7567 | 0 |
| `aq020_perf2` | 0,2 | mantidos | 17,3843 | 0 |
| `aq020_pnh2` | 0,2 | removidos | 10,7567 | 0 |

## Observações (não são previsões)
* `tools/aq_headline.py` importa `tools/replica.py`, que precisa de scipy. Rodando com o `python3` do sistema, sem scipy, parou com `ModuleNotFoundError` nos 4 braços; repetido com um Python que tem scipy, deu o resultado acima. O README já listava scipy como dependência.
* `protocols/aq/docs/SCORES_AQ.json` foi copiado sem alteração e contém um bloco `letter` (rascunho de resposta a revisores, sem nomes).
* Em `protocols/aq/records/protocol.json` os nomes de dois revisores externos foram retirados de duas frases (registrado em `PORT_REPORT_AQ.json` da pasta de trabalho). O `register_scope.py` foi omitido por apontar para um caminho pessoal.
* O `aq` **não** é registrado no estado do plugin de agentes: nenhuma aprovação ou estágio foi criado.
* Os registros históricos (PK, UN) que dizem "14 protocolos / 93 braços" não foram alterados.
* O motor `aq` **não** deve ser usado com o `./project` (`t3`): o `t3` ignora `aqueous_fraction` e rodaria em silêncio com fração 1,0.
