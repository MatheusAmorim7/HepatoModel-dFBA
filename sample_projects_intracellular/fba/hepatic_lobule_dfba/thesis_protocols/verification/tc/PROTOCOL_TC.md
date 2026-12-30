# Protocolo TC — Cache warm-start no `TumorLP`, separação de cronômetro e paridade com `t3`/`aq` (2026-12-29)

Registrado **antes** de criar o código modificado, compilar ou executar qualquer simulação.  
**Natureza:** Verificação de desempenho computacional e paridade numérica (NÃO é calibração nem validação biológica).

---

## 1. Por quê

Nos perfis de execução selados do motor atual, as corridas com rede tumoral (`tumor_network`, MCF7 de 382 reações e 360 metabólitos) levam **~82–84 minutos** no laptop do projeto (Intel Core i5-5200U, 2 núcleos físicos, 3,8 GiB de RAM no WSL2), contra **~15,8 minutos** das corridas só com os 3.000 hepatócitos:

- Sem `tumor_network` (`notebooks/lobule_zonation_per_enzyme_calibrated_2026_12_14/runs/H1_central_k15/profile.json`, 400 passos): `profiled_wall_s = 946,21 s`, `"transport" = 12,10 s`, `"joint_lp_including_assembly_and_certificates" = 765,18 s`.
- Com `tumor_network` (`notebooks/lobule_tumor_t5_2026_12_11/runs/kin_perf2_r150/profile.json`, 600 passos, 178 voxels tumorais × 400 passos = 71.200 chamadas): `profiled_wall_s = 4936,47 s`, `"transport" = 3779,17 s` (**76,6% do tempo total**), `"joint_lp_..." = 956,22 s`.
- Mesmo padrão em `notebooks/lobule_aqueous_fraction_2026_12_18/runs/aq050_perf2/profile.json`: `profiled_wall_s = 5033,59 s`, `"transport" = 3825,13 s` (**76,0%**).

A inspeção do código (`thesis_protocols/engine/aq/main_aq.cpp:107-111` e `tumor_lp.h:20-25`) mostra duas causas combinadas:
1. O cronômetro `timing.mark("transport")` engloba todo o bloco `if(tn_on)` do tumor antes de abrir `joint_lp`.
2. Enquanto os 1.884 voxels de hepatócitos usam warm-start via `cache_kt.h` (`1.128.516 hits`, ~1,24 iterações simplex/LP em `aq050_perf2/cache.json`), `TumorLP::solve()` instancia um `ClpSimplex` do zero e recarrega a matriz `1.124 × 764` (`loadProblem`) em **todas** as 71.200 chamadas (~53 ms/LP).

Acelerar `TumorLP` por warm-start (preservando a paridade numérica exata e o comportamento de rejeição atômica) viabiliza as próximas etapas científicas do plano mestre (`AQD`, `NR`, `PZ`, `TB`) dentro do orçamento de tempo do mestrado.

---

## 2. Desenho

### 2.1 Base de código (cópia isolada, sem tocar em arquivos existentes)
- **Origem selada copiada para `notebooks/gemini_tumor_cache_2026_12_29/src/`:**
  - `thesis_protocols/engine/aq/main_aq.cpp` (sha256 `cc85fe00ebbb9fc8847591ab0e4d19498ea89c6c4c84dd3efebc8781d6499db6`)
  - `thesis_protocols/engine/aq/vascular_aq.h` (sha256 `63cb18df9085454816858efb6f6105075b89a06e3017bdc1fa06d7ce234f2c29`)
  - `thesis_protocols/engine/aq/cache_kt.h` (sha256 `51f77a3109f75f91cfd318e5ac6a28c9f086e82b04e202d1dda06bc3c2ae055f`)
  - `thesis_protocols/engine/aq/tumor_lp.h` (sha256 `efc00d327b175e25671c1722294e91a3fdce6f25c8b3682c74594aa481ce5598`)
  - `thesis_protocols/engine/aq/mcf7_base.lp.txt` (sha256 `0f00a7b2eae4dbf791cd38aacd581cc07c4eae996371bfda50580ada19b1bce8`)
- **Motor derivado:** `notebooks/gemini_tumor_cache_2026_12_29/native_tc`, compilado com as mesmas flags de `thesis_protocols/engine/build_engine.sh` ligando aos mesmos `.o` da raiz (sem recompilar nem alterar `BioFVM/`, `core/`, `modules/` ou `src/`).

### 2.2 O que muda na cópia (`main_tc.cpp` e `tumor_lp.h`) e o que permanece idêntico
- **Muda:**
  1. `TumorLP` ganha um cache opcional `std::map<int, TumorCache>` indexado por índice de voxel `v` (habilitado quando `use_cache == true`, isto é, `argv[5] == "warm"`, e desabilitado em `argv[5] == "cold"`). Na primeira chamada do voxel, carrega a matriz uma única vez (`loadProblem`, `setPrimalTolerance(1e-10)`, `setDualTolerance(1e-10)`); nas chamadas seguintes, atualiza apenas as colunas cujos bounds mudaram via `setColumnBounds(j, lo[j], hi[j])` e chama `dual()`.
  2. Os certificados pós-solve em `TumorLP` (finitude, violação de limites `≤ 2e-7`, resíduo estequiométrico `|S·v| < 2e-7`, e verificação `isProvenPrimalInfeasible()` em caso de falha) permanecem **idênticos**.
  3. Em `main_tc.cpp`, o cronômetro é dividido explicitamente em `"transport"` (apenas `SerialTransport::advance`), `"tumor_lp"` (bloco `if(tn_on)` e `tumor_sink`), `"kinetic_exchange"` (bloco `if(KF>=0)`) e `"joint_lp_including_assembly_and_certificates"`.
  4. Um resumo `tumor_cache.json` (`enabled`, `calls`, `builds`, `hits`, `iterations`) é salvo na pasta de saída do braço.
- **Permanece idêntico:** formulação matemática de `SerialTransport`, `JointTemplate`, `cache_kt.h`, `VAQ = 0.008 * PHI`, `local_pool`, ordem de execução, formato de saída, transação atômica com código `42`, `mcf7_base.lp.txt` e entradas (`control.xml` e `cells.csv`) dos braços selados.

### 2.3 Braços a executar (um por vez, usando cópias literais das entradas seladas com caminho de saída em `notebooks/gemini_tumor_cache_2026_12_29/runs/`)

| Braço | Origem selada | `cache_mode` | Passos | O que testa |
|---|---|---|---|---|
| `tc_cold215` | `T5/kin_perf2_r150` (`dt=0,02`, `start_step=200`, 178 vx tumor) | `cold` (para `TumorLP`; `warm` nos hosts não — `cold` desliga ambos para 15 passos? **Não:** para não gastar 15 min em `cold` nos hosts, `tc_cold215` rodará com flag de ambiente `TUMOR_CACHE=0` mantendo hosts em `warm`!) | 215 (15 passos com tumor) | Equivalência bit-a-bit do caminho `cold` do `TumorLP` contra `T5` |
| `tc_t5_perf2` | `T5/kin_perf2_r150` (`PHI=1,0`, `dt=0,02`, 178 vx tumor) | `warm` (`TUMOR_CACHE=1`) | 600 (completo) | Paridade numérica + speedup + RAM em braço tumoral completo (`PHI=1,0`) |
| `tc_aq050_perf2` | `AQ/aq050_perf2` (`PHI=0,50`, `dt=0,02`, 178 vx tumor) | `warm` (`TUMOR_CACHE=1`) | 600 (completo) | Paridade numérica com `aqueous_fraction=0,50` |
| `tc_t3_ocr150` | `T3/fel_avas_r150_ocr` (`dt=0,005`, `start_step=800`, 178 vx tumor, OCR forçado `1,17`) | `warm` (`TUMOR_CACHE=1`) | até rejeição (esperado `commits=810`) | Preservação exata de `tumor_LP_infeasible` com warm-start |

> **Nota sobre `tc_cold215`:** Uma variável de ambiente opcional `TUMOR_CACHE=0` (padrão `1` quando `cache_mode == "warm"`) desliga apenas o cache do `TumorLP` mantendo `cache_kt.h` dos hepatócitos em `warm`, para isolar o efeito exclusivo do `TumorLP` sem pagar custo de *cold-start* nos 3.000 hepatócitos.

---

## 3. Previsões Numeradas (Com População, Denominador e Critério)

- **TC0 — Compilação limpa:** `build_tc.sh` compila `native_tc` com `rc = 0` usando exatamente os `.o` já presentes na raiz, sem modificar nenhum arquivo fora de `notebooks/gemini_tumor_cache_2026_12_29/`. Denominador: `1` compilação.
- **TC1 — Caminho `TUMOR_CACHE=0` idêntico byte a byte (`tc_cold215`, 215 passos):**
  - População: 5.375 linhas de `ledger.csv` (215 × 25), 215 linhas de `kinetic.csv` e 15 linhas de `tumor_network.csv` (passos 200–214), comparadas contra o prefixo da corrida selada `notebooks/lobule_tumor_t5_2026_12_11/runs/kin_perf2_r150/`.
  - Critério: diferença máxima absoluta `= 0,0` em todas as colunas numéricas (exceto tempo/perfil).
- **TC2 — Paridade numérica de `tc_t5_perf2` (600 passos, `TUMOR_CACHE=1`) contra `T5/kin_perf2_r150`:**
  - População e grandezas:
    1. `ledger.csv` (15.000 linhas) e `kinetic.csv` (600 linhas): erro relativo máximo `≤ 1e-9` nas colunas físicas (e `|ledger_error_pmol| ≤ 1e-9` em todas as 15.000 linhas).
    2. `tumor_network.csv` (400 passos tumorais, passos 200–599): `|Δ objective_sum| / objective_sum ≤ 1e-9` em todos os 400 passos.
    3. `serina41_uM` (média nos 41 voxels do núcleo no último passo): `|rel| ≤ 1e-9` contra `17,384379519296484 µM` (`SCORES_T5.json:bracos.kin_perf2_r150.serina41_uM`).
    4. `O2_media_uM` e `O2_min_uM` no foco (178 voxels, último passo): `|rel| ≤ 1e-9` contra `61,51106304221107` e `60,350497103872314 µM` (`SCORES_T5.json`).
  - *Por que pode falhar:* A LP L1 do MCF7 pode possuir faces ótimas degeneradas com trocas extracelulares diferentes dependendo da base inicial do dual simplex sob warm-start. Se falhar, o desvio será relatado e diagnosticado como degenerescência L1 do MCF7 (sem mascarar nem relaxar tolerâncias).
- **TC3 — Paridade numérica de `tc_aq050_perf2` (600 passos, `TUMOR_CACHE=1`, `PHI=0,50`) contra `AQ/aq050_perf2`:**
  - População: 15.000 linhas de `ledger.csv`, 600 de `kinetic.csv`, 400 de `tumor_network.csv`, mais `serina41_uM` (ref. `17,384335124022055 µM`) e `O2_media_uM` (ref. `63,430406511174276 µM`, `SCORES_AQ.json`).
  - Critério: erro relativo máximo `≤ 1e-9` em todas as grandezas físicas e `|ledger_error_pmol| ≤ 1e-9`.
- **TC4 — Preservação exata de rejeição atômica (`tc_t3_ocr150`, `TUMOR_CACHE=1`) contra `T3/fel_avas_r150_ocr`:**
  - População: código de saída e campos de `rejection.json` (`notebooks/lobule_tumor_t3_2026_12_11/runs/fel_avas_r150_ocr/rejection.json`).
  - Critério: `rc = 42`, `kind == "tumor_LP_infeasible"`, `commits == 810`, `failed_voxel == 1228`, `LP_calls == 1381860`.
  - *Por que pode falhar:* Um solver `ClpSimplex` reaproveitado em warm-start pode retornar status numérico distinto ou exigir reset de base quando `setColumnBounds` torna o problema primal-inviável. Se falhar, documentamos o defeito de warm-start em inviabilidade.
- **TC5 — Ganho de desempenho e separação de cronômetro em `tc_t5_perf2` (600 passos):**
  - Denominador: tempo de parede selado `4936,47 s` (`kin_perf2_r150/profile.json`).
  - Critérios:
    1. `profiled_wall_s ≤ 1500 s` (speedup `≥ 3,29×`, ~25 min ou menos).
    2. `phases["tumor_lp"] ≤ 250 s` (contra `~3765 s` embutidos em `"transport"` na referência).
    3. `phases["transport"] ≤ 40 s` (transporte puro dos 25 campos).
    4. Em `tumor_cache.json`: `builds == 178` e `hits == 71022` (`71200 - 178`).
  - *Por que pode falhar:* Alta rotatividade de base no transiente inicial do tumor ou sobrecarga de cache L3/RAM no i5-5200U.
- **TC6 — Uso de memória e integridade do repositório:**
  - População: `peak_RSS_kB` nos braços aceitos (`tc_t5_perf2`, `tc_aq050_perf2`) e integridade de arquivos externos.
  - Critérios:
    1. `peak_RSS_kB ≤ 1.350.000 kB` (`≤ 1,35 GB`, contra `1.039.444 kB` na referência).
    2. `0` arquivos alterados em `thesis_protocols/`, `BioFVM/`, `core/`, `modules/`, `src/` ou em pastas seladas de `notebooks/`.

---

## 4. Se Falhar

- **Falha em TC2 ou TC3 (paridade):** O cache `TumorLP` **não** será adotado nos protocolos científicos seguintes até diagnosticarmos se a diferença vem de degenerescência legítima da norma L1 (mesmo `objective_sum`, trocas diferentes) ou de bug de atualização de bounds.
- **Falha em TC4 (rejeição):** O cache `TumorLP` será considerado inseguro para fronteiras de inviabilidade e não será adotado sem correção pré-registrada.
- **Falha em TC5 (speedup):** Relataremos o ganho real medido; se o ganho for marginal, investigaremos o gargalo real revelado pelo cronômetro separado.

---

## 5. Fora do Escopo

- Qualquer mudança no modelo biológico, na rede metabólica (`host_atpm21.6.xml`, `mcf7_base.lp.txt`), nos parâmetros de transporte (`ge`, `gw`, `dt`, `local_pool`, `o2_buffer`), ou nos resultados selados de `T3`, `T5` e `AQ`.
- Alterar `thesis_protocols/`, `BioFVM/`, `core/`, `modules/`, `src/` ou arquivos rastreados do Git.
- Reparo de estoques/fluxos, clipping de negativos, relaxamento de ATP ou alegação de validação biológica.
- `git add`, `commit` ou `push`.

---

## 6. Custo Computacional Estimado

- **Execução:** estritamente **1 braço por vez** (máquina de 3,8 GiB de RAM no WSL2; verificado `2,9 GiB` disponíveis antes do registro).
- **Tempo estimado:**
  - Compilação (`TC0`): ~30 s.
  - `tc_cold215` (`TC1`, 215 passos): ~5–6 min.
  - `tc_t5_perf2` (`TC2`, 600 passos): ~18–25 min.
  - `tc_aq050_perf2` (`TC3`, 600 passos): ~18–25 min.
  - `tc_t3_ocr150` (`TC4`, 810 passos a `dt=0,005`, só 10 passos com tumor): ~20–25 min.
  - **Total dos 4 braços:** ~60–80 min (podendo ser rodado em dois blocos: bloco A = `TC0+TC1+TC2` em ~25–30 min; bloco B = `TC3+TC4` em ~40–50 min).
- **RAM:** ~1,1–1,3 GB por braço.
- **Disco:** ~3,5 GB temporários em `notebooks/gemini_tumor_cache_2026_12_29/runs/`.
