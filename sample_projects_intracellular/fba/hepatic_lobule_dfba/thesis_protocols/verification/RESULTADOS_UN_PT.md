# Protocolo UN: resultados (2026-12-17)

**Pergunta (do pesquisador):** "então não existe um modelo único?" → "Vamos agora tentar a unificação do modelo".

**Resposta curta:** agora existe um motor só. O motor `t3` rodou de novo os **64 braços** que tinham sido produzidos pelos motores antigos
(`ts2`, `kt`, `hb`, `t2`), e tudo o que foi comparado saiu **idêntico bit a bit**. O pacote de reprodução passou a usar só o `t3` em todos os 14 protocolos.
Os motores antigos ficam no pacote apenas como histórico.

**Placar:** UN **7/7**; emenda A1 **2/3** (a falha é um `__pycache__` do Python, ignorado pelo Git; detalhe abaixo).

## Por que funcionou (lido no código antes de rodar)
O modelo científico sempre foi um só: mesma rede de 225 reações, malha, transporte e 3000 hosts. Cada motor novo só **acrescentou** um recurso opcional no XML:
- `kt`: troca cinética de serina;
- `hb`: correção do hematócrito no O2;
- `t2`: rede tumoral, foco avascular, número de hosts;
- `t3`: OCR forçado do tumor.

Sem o elemento no XML, o padrão devolve a expressão antiga. No T2 v2, o transporte já tinha sido reescrito para manter a mesma estrutura de
contas, para não mudar o último bit. A previsão registrada era igualdade bit a bit. Ela se confirmou.

## Previsões e resultados
| Previsão | Resultado |
|---|---|
| **UN-1** compilar o `t3` do pacote; sha256 igual ao do PK | **passou**: rc 0, 22 s, `ac0f4bcd…` igual (compilação determinística) |
| **UN-2** as 64 entradas antigas são aceitas pelo `t3` (rc 0 ou 42) | **passou**: 58 rc 0 e 6 rc 42 (exatamente as 6 rejeições esperadas); 0 outros |
| **UN-3** 60 braços de largura idênticos | **passou**: 60/60 (6 PAR20 completos, 4 rejeições no passo 0 idênticas em todos os campos, 50 prefixos de 10 passos) |
| **UN-4** rejeições longas no mesmo passo | **passou**: `nh/U100_on` depois de 53 passos e `hbf/U080_on_hb` depois de 81, com `rejection.json` idêntico |
| **UN-5** braços longos completos idênticos | **passou**: `hbf/S_Ex_hb` (400 passos) e `t2/fel_avas_r150` (600 passos, tumor a partir do 200). Serina do foco = **12,097783687609283 µM**, os mesmos dígitos do SCORES_T2 |
| **UN-6** pacote intocado durante as corridas | **passou**: 544 arquivos, nenhum mudou |
| **UN-7** pastas seladas intocadas, `git status` igual | **passou**: 2170 arquivos de 16 pastas sem mudança; `git status` idêntico |

**O que "idêntico" quer dizer aqui:**
- `ledger.csv`, `kinetic.csv` e `tumor_network.csv` são iguais caractere por caractere.
- Os estados de campo, fluxos de todos os hosts, vaso e fluxos tumorais descomprimidos são iguais byte a byte às corridas originais seladas
  (**12,0 GB** comparados).
- `rejection.json` e `summary.json` são iguais em todos os campos (menos a memória de pico).
- **Informativo, fora da pontuação:**
  - os despejos `rejected_*.f64` das 6 rejeições, `tumor.csv` (56/56), `bounds.f64` e `hosts.csv` (64/64) também são idênticos;
  - a checagem informativa marcou `rejected_*` como "ausentes" em 8 braços truncados. Os originais desses braços rejeitaram depois do passo 10,
    e a corrida truncada parou antes, então isso é esperado. É uma falha da minha checagem informativa, não uma divergência.

**Custo:** 181 min de motor no total, cerca de 1h35 de relógio com 2 em paralelo. O `fel_avas_r150` sozinho levou 80 min (o original levou 78).

## Dois defeitos do pacote, achados por este protocolo e corrigidos
1. **`engine/build_engine.sh` sem bit de execução** (`-rw-r--r--`).
   - **Efeito:** o README, o `run_arm.py` e a **célula 3 do notebook do Colab** o chamavam diretamente, então o "Run all" do Colab falharia com
     *Permission denied* no passo de compilação.
   - **Ação:** durante o protocolo, compilei com `bash build_engine.sh` para não mexer no pacote. Depois da pontuação, apliquei `chmod +x`, e as três
     chamadas passaram a usar `bash`.
2. **`verify_arm.py` com checagem de rejeição vazia.**
   - **Causa:** procurava os campos `step`/`accepted_steps`, mas o motor grava `commits`.
   - **Efeito, demonstrado nas saídas reais do UN:**
     - aceitaria uma corrida rejeitada no passo errado (caso negativo construído: antigo REPRODUCED, novo DIFFERS);
     - recusaria um teste truncado válido de um braço rejeitado mais tarde (`nh/U060_on` com 10 passos: antigo DIFFERS, novo REPRODUCED).
   - **Correção:** compara `commits`, `kind` e `failed_voxel` (`--strict`: todos os campos) e confere o número de linhas do ledger.

## Regra de decisão aplicada (só depois da pontuação e da fotografia "depois")
- `protocols.json`: `engine = "t3"` nos 14 protocolos; o motor histórico ficou em `original_engine`.
- `tools/run_arm.py`: build via `bash`; docstring atualizada. `tools/verify_arm.py`: a versão corrigida. `chmod +x` em `build_engine.sh` e nas ferramentas.
- `engine/build_engine.sh`: cabeçalho diz que o `t3` é o motor e que os outros são histórico.
- Notebook: célula 3 via `bash`; célula 4 mostra o motor original de cada protocolo.
- README: seção **One engine** com o alcance exato da evidência; a seção de verificação foi atualizada (inclui os dois defeitos).
- `verification/`: cópias deste protocolo, da emenda e deste relatório.

## Emenda A1: teste de ponta a ponta do pacote editado (registrada antes de rodar)
Este é o caminho que um usuário segue, sem binário prévio.
- **A1-1 passou.** `run_arm.py nh U100_on --steps 5` disparou sozinho `bash build_engine.sh t3`, e o sha256 saiu igual.
- **A1-2 passou.** `nh/U100_on` (ex-`ts2`) e `t2/fel_avas_r150` (ex-`t2`, com `cells.csv`) com 5 passos: `REPRODUCED` e ledger idêntico em texto.
  No primeiro caso, o `verify_arm.py` antigo teria dito DIFFERS.
- **A1-3 falhou como escrito.** Previ que nenhum `__pycache__` sobraria, mas o próprio `run_arm.py` (ao importar `materialize.py`) criou
  `tools/__pycache__/`. Isso é comportamento normal do Python, e o `.gitignore` do pacote ignora essa pasta (conferido com `git check-ignore`).
  Removi a pasta depois da pontuação, e o `build/` foi apagado como previsto. A lista de arquivos voltou a ser a de antes (544).

## O que NÃO foi verificado
- **Profundidade:** os 50 braços truncados, além do passo 9. O caminho do tumor do `t2` só foi exercido no `fel_avas_r150`; os outros 7 braços tumorais do `t2` rodaram só 10 passos.
- **Ambiente:** outras CPUs e outros compiladores (fora desta máquina, espera-se concordância perto de 1e-9, não bit a bit); o Colab.
- **Alcance da afirmação:** é sobre a **amostra** testada mais o argumento do código, não sobre as 64 corridas completas. O README diz isso.

## O que isso muda para a tese e o artigo
Nada nos números: todos os resultados continuam os mesmos, agora reproduzidos por um motor só. Para o artigo (placeholder da v5, depois do push), dá para
escrever "um único motor reproduz todos os protocolos". **Não** é calibração nem validação: é só reprodutibilidade numérica.

## Arquivos
`PROTOCOL_UN.md`, `EMENDA_A1.md`, `register_scope.py`/`register_a1.py` (+ `protocol*.json`, `approval_record*.json`, `registration*.json`, `GATE*.json`),
`snapshot_sealed.py` → `sealed_mtimes.json`/`sealed_mtimes_after.json`, `git_status_before.txt`, `run_un.py` → `status_runs.jsonl`/`run_un.log`,
`analyze_un.py` → `SCORES_UN.json`/`compare_un.csv`, `SCORES_A1.json`, `a1_log.txt`, `package_fixes/verify_arm.py`, `build/native_t3`, `work/` (3,7 GB) e `work_a1/`.
