# Protocolo UN — unificação do motor do pacote de reprodução (2026-12-17)

**Não é uma pergunta científica nova.** O pesquisador perguntou se "não existe um modelo único" e pediu: *"Vamos agora tentar a unificação do
modelo"*. O modelo científico é um só (mesma rede de 225 reações, mesma malha, mesmo transporte, mesmos 3000 hosts). Mas o pacote
`sample_projects_intracellular/fba/hepatic_lobule_dfba/thesis_protocols/` hoje compila **5 versões do motor** (`ts2`, `kt`, `hb`, `t2`, `t3`),
porque cada protocolo foi executado com o motor da época. Este protocolo mede se o motor **mais novo, `t3`, sozinho reproduz os 64 braços**
que foram produzidos pelos 4 motores antigos. Se reproduzir, o pacote passa a usar um motor só.

Eu **não faço nenhuma operação de Git**. As corridas escrevem só nesta pasta nova.

## Base no código (lida antes do registro)
Comparação token a token dos `main_*.cpp` do pacote (linhagem `ts2 → kt → hb → t2 → t3`) e dos cabeçalhos trocados:
- `ts2 → kt`: acrescenta `<kinetic_exchange>` (sem o elemento, `KF = -1` e nada muda). Troca `src/cadence/cache.h` por `cache_kt.h`: a única
  diferença é aceitar mudança de limites **só** em colunas cinéticas; quando os limites não mudam, o laço novo não faz nada. Fora da cinética, uma
  mudança de limite já abortava antes e continua abortando.
- `kt → hb`: `o2_buffer_flow` com padrão `beta`. Sem o atributo, a expressão `plasma/SECT*(1+betaF)` é idêntica à antiga.
- `hb → t2`: número de hosts e `occupied` lidos do caso, com padrão 3000 e 1884. `wall_off` gera `wallw`, que vale 1,0 em todos os voxels quando
  não há elemento. `vascular_t2.h` (T2 v2) foi escrito **mantendo a estrutura das expressões** para que a contração FMA seja idêntica com w = 1.
  Essa é a lição do T2 v1, que falhou a paridade no último bit. `<tumor_network>` é opcional.
- `t2 → t3`: `o2_forced_mmol_gDW_h` com padrão 0 (sem efeito).

**Previsão do código:** com as entradas dos motores antigos, o `t3` percorre as mesmas operações de ponto flutuante na mesma ordem, e o resultado
deve ser **idêntico bit a bit**. O que o código não garante, e por isso é testado: (i) que o `src/` e os objetos `.o` da raiz não mudaram desde
2026-12-08 de um jeito que afete os braços antigos; (ii) que a compilação atual não reordena nada nas expressões novas.

## O que é executado (tudo nesta pasta)
- **R1** compilar o `t3` do pacote com `engine/build_engine.sh t3 <esta pasta>/build/native_t3`.
- **R2 (largura)** 60 braços: todos os 64 braços não-t3 do pacote (zu 7, nu 5, nh 6, kt 6, ap 7, hb 9, hbf 14, t2 10) menos os 4 de R3.
  Cada um é materializado a partir do pacote com `@ENGINE@ → engine/t3`, como no pacote unificado, e roda com o `native_t3` de R1.
  - Os 6 braços `PAR20*` (20 passos) rodam **completos**.
  - As 4 rejeições no passo 0 (`ap/FEL_U021_NAGS`, `ap/LO_U019`, `ap/VDP_U021`, `hbf/VDP_U021_hb`) também ficam completas por natureza.
  - Os outros 50 são truncados em **10 passos** (0–9). O caminho do tumor do `t2` (a partir do passo 200) **não** é exercido nesses truncados.
- **R3 (profundidade, sem truncar)**:
  - `nh/U100_on` (`ts2`; rejeitado depois de 53 passos aceitos);
  - `hbf/U080_on_hb` (`hb` + `o2_buffer_flow`; rejeitado depois de 81);
  - `hbf/S_Ex_hb` (`hb` + cinética + `o2_buffer_flow`; 400 passos completos);
  - `t2/fel_avas_r150` (`t2`: rede tumoral, `wall_off`, `hosts`/`occupied`, `cells.csv`; 600 passos, 400 deles com tumor; ~78 min na corrida original).
- No máximo 2 execuções em paralelo; cada braço numa pasta própria `work/<protocolo>/<braço>/`.

Total: 64 braços executados. **14 comparados por inteiro** (4 de R3 + 6 PAR20 + 4 rejeições no passo 0) e 50 no prefixo de 10 passos.

## Comparações (definidas antes)
Para cada braço, contra a referência:
- **Texto:** `ledger.csv` comparado linha a linha com as primeiras linhas da referência do pacote (`reference/<braço>/ledger.csv.gz`). Mesma regra
  para `kinetic.csv` e `tumor_network.csv`, quando existem na corrida original.
- **Binários:** os fluxos descomprimidos de `states.f64.gz`, `fluxes.f64.gz`, `vessel.f64.gz` e `tumor_fluxes.f64.gz`, comparados com os da corrida
  original selada (`notebooks/<pasta-fonte>/runs/<braço>/`), quando existem nas duas.
  - Corrida completa: comprimentos iguais e todos os bytes iguais.
  - Truncada: o fluxo novo é um prefixo exato do original. A checagem prévia nas saídas do PK mostrou que corridas truncadas não escrevem bloco extra
    no fim (HC 30 passos: 45 MB de estados e 162 MB de fluxos, prefixo exato).
- **Rejeição:** se a referência rejeitou antes do fim dos passos rodados, a corrida nova deve rejeitar com o **mesmo** `rejection.json` (todos os campos:
  tipo, voxel que falhou, chamadas de LP, commits…). Se a referência não rejeitou dentro dos passos rodados, a nova também não pode rejeitar.
- **Resumo:** em corridas completas não rejeitadas, `summary.json` igual em todos os campos, exceto `peak_RSS_kB`, que é medida do sistema.
- Informativo, fora da pontuação: `bounds.f64` e `hosts.csv` byte a byte.

## Previsões (fixadas ANTES de qualquer execução)
- **UN-1 (compilação).** `build_engine.sh t3` termina com rc 0. O sha256 do binário é **igual** ao do binário do PK
  (`ac0f4bcdefb334492593537357cd545f0a867cb79dfcb368f019406b8c1cb4d2`): mesma máquina, mesmo g++ desde 2026-12-15, mesma fonte.
- **UN-2 (aceitação).** As 64 entradas são aceitas pelo `t3`: toda corrida termina com rc 0 ou 42, nunca com outro código (nenhuma checagem `need()`
  nova do motor recusa uma entrada antiga).
- **UN-3 (largura).** Nos 60 braços de R2, todas as comparações acima passam com **igualdade exata**: texto idêntico, bytes idênticos e rejeições
  idênticas. As 4 rejeições no passo 0 ficam idênticas em todos os campos.
- **UN-4 (rejeições longas).** `nh/U100_on` rejeita depois de **53** passos aceitos e `hbf/U080_on_hb` depois de **81**. Os dois com `rejection.json`
  idêntico ao original, e ledger e binários idênticos em todos os passos aceitos.
- **UN-5 (completos longos).** `hbf/S_Ex_hb` (400 passos) e `t2/fel_avas_r150` (600 passos) ficam idênticos em tudo: ledger, kinetic,
  tumor_network, states, fluxes, vessel, tumor_fluxes e summary. Consequência: a serina do foco do T2 (`serina_foco41_uM` = 12,0978 µM no
  SCORES_T2) é reproduzida **por construção**, e confiro esse valor diretamente a partir do `states.f64.gz` novo.
- **UN-6 (pacote intocado pelas corridas).** Nenhum arquivo do pacote muda durante R1–R3 (mtime e tamanho, fotografia antes). As edições da regra
  de decisão abaixo só acontecem **depois** da pontuação.
- **UN-7 (selados).** As pastas seladas fotografadas ficam inalteradas (mtime e tamanho), e o `git status` fica igual ao de antes.

## Regra de decisão (não é previsão)
- **Se UN-2, UN-3, UN-4 e UN-5 passarem**, o pacote passa a ter um motor só:
  - `protocols.json`: `engine = "t3"` em todos os 14 protocolos, com o motor histórico guardado em `original_engine`.
  - README: uma seção "um motor", com o alcance exato da evidência (14 braços completos + 50 prefixos + argumento de código; não são os 64
    braços completos).
  - As fontes `ts2`/`kt`/`hb`/`t2` ficam no pacote só como proveniência, sem serem necessárias.
  - Uma cópia sanitizada deste protocolo e do resultado vai para `verification/`.
- **Se qualquer um falhar**, o pacote mantém os 5 motores, a divergência é relatada como resultado (passo, coluna, braço), e **nada é ajustado**
  no motor para forçar igualdade.

## Fora do escopo
Mudar motor, parâmetros ou resultados oficiais; reparos de estoque, concentração ou fluxo; relaxar ATP; remover hosts; tocar `BioFVM/`, `core/` ou `modules/`;
editar o `src/` do projeto; qualquer alegação de calibração ou validação biológica; troca do modelo aceito; `git add`, commit ou push; promoção formal de estágio.
Declarado como **não verificado**: os 50 braços truncados além do passo 9; os braços do `t2` com tumor além do `fel_avas_r150`; outras CPUs e outros compiladores; o Colab.
