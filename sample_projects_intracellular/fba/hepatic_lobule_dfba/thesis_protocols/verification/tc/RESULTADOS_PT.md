# Protocolo TC — Resultados (2026-12-29)

**Escopo:** Verificação de desempenho computacional e paridade numérica do cache *warm-start* em `TumorLP` e da separação de cronômetro em cópia isolada de `engine/aq/`. **Não é calibração nem validação biológica.**  
**Protocolo selado antes da execução:** `PROTOCOL_TC.md` (sha256 `bc89ffeb03ebc5e62f2920f9c17e427c1c8415448078965c3389826fb3826c78`, verificado `OK` após a pontuação).  
**Motor compilado:** `native_tc` (sha256 `d36505b12c9fd289be044191dd6f4874c168c140db43554e8927da9a25d15870`, compilado em 24 s sobre os `.o` da raiz).  
**Números completos:** `SCORES_TC.json` (gerado por `score_tc.py`).

## Placar: 7/7

| ID | Previsão registrada | Obtido | Veredito |
|---|---|---|---|
| **TC0** | Compilação limpa (`rc = 0`, `0` arquivos externos alterados) | `rc = 0` em 24 s; `git diff --name-only = []` | **PASSA** |
| **TC1** | `tc_cold215` (`TUMOR_CACHE=0`, 215 passos) idêntico byte a byte ao prefixo de `T5/kin_perf2_r150` | `max_abs_diff = 0,0` e `exact_text_match = True` em `ledger.csv` (5.375 linhas), `kinetic.csv` (215) e `tumor_network.csv` (15) | **PASSA** |
| **TC2** | `tc_t5_perf2` (`PHI = 1,0`, 600 passos, `TUMOR_CACHE=1`) a `≤ 1e-9` de `T5/kin_perf2_r150` | `serina41_uM`: `0,0`; `O2_min_uM`: `0,0`; `O2_media_uM`: `2,22e-16`; `tumor_obj_sum`: `1,11e-15`; `max_phys_rel` (15.000 `ledger` + 600 `kinetic`): `6,73e-15`; livro-razão `≤ 2,17e-13` pmol | **PASSA** |
| **TC3** | `tc_aq050_perf2` (`PHI = 0,50`, 600 passos, `TUMOR_CACHE=1`) a `≤ 1e-9` de `AQ/aq050_perf2` | `serina41_uM`: `0,0` (`17,384335124022055 µM`); `O2_media_uM`: `0,0` (`63,430406511174276 µM`); `O2_min_uM`: `0,0`; `tumor_obj_sum`: `1,11e-15`; `max_phys_rel`: `1,70e-15`; livro-razão `≤ 2,29e-13` pmol | **PASSA** |
| **TC4** | `tc_t3_ocr150` (`T3/fel_avas_r150_ocr`, `TUMOR_CACHE=1`) preserva rejeição exata | `rc = 42`; todos os 8 campos de `rejection.json` idênticos (`kind = "tumor_LP_infeasible"`, `commits = 810`, `failed_voxel = 1228`, `LP_calls = 1381860`) | **PASSA** |
| **TC5** | Desempenho em `tc_t5_perf2`: `wall ≤ 1500 s`, `tumor_lp ≤ 250 s`, `transport ≤ 40 s`, `builds = 178`, `hits = 71022` | `wall = 940,98 s` (**5,25×** vs `4936,47 s`), `tumor_lp = 54,39 s`, `transport = 8,83 s`, `joint_lp = 726,17 s`, `builds = 178`, `hits = 71022`, `iterations = 164.026` | **PASSA** |
| **TC6** | `peak_RSS_kB ≤ 1.350.000 kB` e `0` alterações externas | `1.066.008 kB` (`TC2`) e `1.066.248 kB` (`TC3`, ~1,07 GB, `+27 MB` sobre a referência); `0` arquivos rastreados alterados | **PASSA** |

---

## Decomposição de Desempenho (Antes vs. Depois)

| Braço (600 passos, 178 vx tumor) | Motor selado (`t3`/`aq`) | `native_tc` (`TUMOR_CACHE=1`) | Speedup |
|---|---|---|---|
| `kin_perf2_r150` (`PHI = 1,0`) | `4.936,47 s` (`82,3 min`) | **`940,98 s` (`15,7 min`)** | **5,25×** |
| `aq050_perf2` (`PHI = 0,50`) | `5.033,59 s` (`83,9 min`) | **`959,99 s` (`16,0 min`)** | **5,24×** |

### Perfis internos no `native_tc` (`tc_t5_perf2`)
- `joint_lp_including_assembly_and_certificates` (1.130.400 LPs conjuntos de 3.000 hepatócitos): **`726,17 s` (77,2%)**
- `binary_output` (gzip de `states`, `vessel`, `fluxes`, `tumor_fluxes`): **`61,86 s` (6,6%)**
- `tumor_lp` (71.200 LPs de MCF7, 178 builds + 71.022 hits, `164.026` iterações totais): **`54,39 s` (5,8%)** — antes `~3.765 s` (~69× mais lento, embutido em `"transport"`!)
- `post_scheduler_validation`: **`43,83 s` (4,7%)**
- `transport` puro (600 passos × 25 campos via `SerialTransport`): **`8,83 s` (0,9%)**
- `kinetic_exchange`: **`1,97 s` (0,2%)**

## Leitura Técnica e Observações
1. **Sem degenerescência de troca sob warm-start nos braços testados:** Os 71.200 LPs de MCF7 em `tc_t5_perf2` e `tc_aq050_perf2` concordaram com a referência *cold-start* até precisão de máquina (`≤ 6,73e-15` relativo nos balanços físicos e `0,0` em `serina41_uM`).
2. **Inviabilidade primal sob warm-start preservada:** Em `tc_t3_ocr150`, `ClpSimplex::dual()` após `setColumnBounds` retornou `isProvenPrimalInfeasible()` exatamente no mesmo passo (`commits = 810`), no mesmo voxel (`1228`) e com a mesma contagem de chamadas (`1381860`), provando segurança para uso em protocolos que exploram fronteiras de inviabilidade.
3. **Observação de auditoria:** Durante a escrita de `score_tc.py`, notou-se que `tumor_network.csv` grava 4 nomes no cabeçalho para 29 colunas numéricas; o parser foi fixado em `skiprows=1, header=None` (coluna 2 = `objective_sum`), sem alterar nenhum critério de `PROTOCOL_TC.md`.

## Reprodução
```bash
bash notebooks/gemini_tumor_cache_2026_12_29/build_tc.sh
# Executar um braço por vez com ATPM_EXPECTED=21.6 TUMOR_CACHE=1 (ver score_tc.py para caminhos)
.venv-fastcore/bin/python notebooks/gemini_tumor_cache_2026_12_29/score_tc.py
```

## O que não foi verificado
- Paridade binária em outras CPUs/compiladores (testado apenas na máquina do projeto, Ubuntu 24.04 WSL2, g++ 13.3.0).
- Braços sem tumor (`hc`, `zu`, `nu`, `ap`, `hb`) — neles `TN == nullptr`, logo o bloco `tumor_lp` não é ativado e o tempo de execução não muda.
