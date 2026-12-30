# Protocolo AQD — Transporte Monolítico de $O_2$ no Espaço de Disse ($\phi = 0,049$, sem `local_pool`) e Mistura Portal–Arterial (2026-12-29)

Registrado **antes** de criar o código C++ do motor `native_aqd`, compilar ou executar qualquer simulação nativa.  
**Natureza:** Verificação numérica e análise de sensibilidade fisiológica com propagação de intervalos. **Não é calibração nem validação biológica.**

---

## 1. Por quê

Este protocolo ataca diretamente duas limitações abertas do relatório de 23/12/2026 (`notebooks/report_full_2026_12_23/fonte_numerada_pt.md`, seções 3.2, 3.7 e Perguntas 1 e 3 aos revisores):

1. **Pergunta (1) — A fração aquosa e o contorno da condutância `gw` no oxigênio (`AQ`):**
   - No protocolo `AQ` (`notebooks/lobule_aqueous_fraction_2026_12_18/RESULTADOS_PT.md:70-92`), a serina do foco foi invariante entre $\phi = 1,0$, $0,50$ e $0,20$ (`< 5 ppm`), mas o **oxigênio tecidual derivou até `+6,5%`** (e derivaria **`+8,4%`** em $\phi = 0,049$ segundo `PREFLIGHT_AQD.json`), porque `298` ($\phi=1,0$), `972` ($\phi=0,50$) e `1.884/1.884` ($\phi=0,20$) voxels ocupados esvaziam de $O_2$ dentro do passo `dt = 0,02 min` por *Lie splitting* e sacam o déficit diretamente do nó de sangue (`local_pool = 1`), contornando a condutância finita `gw = 3,504 nL/min` da parede sinusoidal.
   - Na EDO contínua $\phi V_0 \frac{dC}{dt} = \mathcal{L}(C, B) + R$, $\phi$ multiplica apenas $\frac{dC}{dt}$ e **deve cancelar identicamente no estado estacionário também para o oxigênio**.
   - **Solução matemática proposta:** Substituir o *Lie splitting* + `local_pool` no campo `oxygen` por **1 passo de Euler implícito monolítico acoplado transporte + fonte metabólica** (`SerialTransport::advance_source`, somando $\Delta q_{O_2, i} / \Delta t$ ao RHS da mesma matriz fatorada em banda + Schur, custo extra de CPU `≈ 0 s`), com **`local_pool` desativado para `oxygen`** e orçamento local garantido pelo **Teorema de Positividade da M-Matriz**:
     $$u_{i,\max}^{(O_2)} = \text{VAQ} \, c_i^{\text{old}} + \Delta t \, g_{w,i} \, b_{k(i)}^{\min}, \qquad b_k^{\min} = \frac{\frac{V_{\text{eff}}}{\Delta t} b_k^{\text{old}} + F_{\text{eff}} b_{k-1}^{\min}}{\frac{V_{\text{eff}}}{\Delta t} + F_{\text{eff}} + g_w m_{w,k}}$$
     Como a matriz implícita $M$ de `SerialTransport` é uma M-matriz ($M^{-1} \ge 0$), $u_i \le u_{i,\max}^{(O_2)} \implies c^{\text{new}} \ge 0$ e $b^{\text{new}} \ge b^{\min} > 0$ **sem clipping, sem sub-passos e sem contornar `gw`** (com $g_{w,i} = 0$ preservado em focos avasculares!).

2. **Pergunta (3) — Tensão pericentral de $O_2$ (`45,2 mmHg` vs `30–35 mmHg`) e dessaturação venosa portal (`A19`):**
   - A suposição `A19` (`ASSUMPTIONS.md:65`) usa saturação de entrada $S_{\text{in}} = 0,95$ (sangue arterial puro: *"portal desaturation not represented"*).
   - Propagando o intervalo fisiológico da mistura **70–80% veia porta ($S_{\text{pv}} \in [0,70;\, 0,85]$) + 20–30% artéria hepática ($S_a \in [0,95;\, 0,98]$)** documentado em `LITERATURA_O2_PORTAL.md`, $S_{\text{in}} \in [0,750;\, 0,889]$ (ponto central `0,8275`), mantendo **`ATPM = 21,6` e `VO2 = 43 mL/min` inalterados**, o pré-voo (`PREFLIGHT_AQD.json`) mostra que a $pO_2$ pericentral estimada por Hill cai de `45,0–45,2 mmHg` para **`31,2–39,6 mmHg` (central `35,4 mmHg`)**, entrando na faixa clássica sem ajuste de parâmetros, e permite testar se o canto inferior ($S_{\text{in}} = 0,750$, onde o $O_2$ tecidual cai de `~61 µM` para `~37,9 µM`) mantém todos os veredictos metabólicos e de serina intocados no espaço de Disse ($\phi = 0,049$).

---

## 2. Desenho

### 2.1 Base de código
- Cópia isolada de `notebooks/gemini_tumor_cache_2026_12_29/src/` (`native_tc`, sha256 `d36505b12c9fd289be044191dd6f4874c168c140db43554e8927da9a25d15870`) para `notebooks/gemini_aq_disse_portal_o2_2026_12_29/src/`, compilada como `native_aqd`.
- **Um único atributo XML opcional novo** em `<finite_resource_control o2_monolithic="true">`, padrão `false`:
  - Quando ausente ou `false`: executa exatamente o código de `native_tc` (paridade bit a bit).
  - Quando `true`:
    1. Para `f == 0` (`oxygen`), `avail_lp[v][0]` usa o orçamento físico da parede $u_{v,\max}^{(O_2)} = \text{VAQ} \, c_{v,0}^{\text{old}} + \Delta t \, g_{w,v} b_{k(v)}^{\min}$ (sem somar `Veff * vessel_prop / mnode`). As taxas do passo continuam lendo o estado de início de passo consistente, e após o commit dos LPs o campo `0` é atualizado por `transport_o2.advance_source(c_old, vessel[0], Cin[0], dq_o2, c_new, b_new, inc[0], outg[0], res[0])`.
    2. Em `advance_source`, o certificado discreto verifica a equação acoplada `VAQ*(c_i - c_old_i) - dt*gwi*(b_k - c_i) - dt*ge*lap(c)_i - dq_i == 0` (`residual < 1e-10` pmol), o balanço global `after - before - inc + outg - sum(dq) == 0` (`< 1e-9` pmol), e **proíbe `local_pool` e valores negativos** (`need(c_new[v] >= 0 && b_new[k] >= 0, "Negative_monolithic_O2")`, forçando `o2_drained_voxels == 0`).
    3. Os demais 24 campos permanecem inalterados. *(Nota de auditoria registrada no pré-voo: nos demais 24 campos, `serine` tem `0` voxels drenados em todas as frações até `0,049`; apenas `glycerol`, que se esgota nos segmentos pericentrais 3–7, utiliza `local_pool` nos segmentos depletados.)*

### 2.2 Braços a executar (600 passos cada, tumor entra no passo 200, `dt = 0,02 min`, 1 braço por vez)

| Braço | Origem `T5` | Hosts no foco | $\phi$ (`aqueous_fraction`) | `o2_monolithic` | Entrada $O_2$ ($S_{\text{in}}$, $C_{\text{in}}$ mM, $\beta$, $\beta_F$) | O que testa |
|---|---|---|---|---|---|---|
| `aqd_par30` | `kin_perf2_r150` (30 passos) | sim (3000) | `1,0` (ausente) | `false` (ausente) | `A19` original (`0,078686`, `107,45`, `185,58`) | Paridade bit a bit com `native_tc` / `t3` |
| `aqd100_perf2` | `kin_perf2_r150` | sim (3000) | `1,000` | `true` | `A19` original (`0,078686`, `107,45`, `185,58`) | Referência monolítica em $\phi = 1,0$ (0 voxels drenados de $O_2$) |
| `aqd049_perf2` | `kin_perf2_r150` | sim (3000) | `0,049` (Disse) | `true` | `A19` original (`0,078686`, `107,45`, `185,58`) | Invariância exata de $O_2$ e serina em $\phi = 0,049$ com hepatócitos |
| `aqd049_pnh2` | `kin_pnh2_r150` | não (2714; 286 não criados a priori) | `0,049` (Disse) | `true` | `A19` original (`0,078686`, `107,45`, `185,58`) | Preservação do efeito $H_2$ e cruzamento de $K = 12,8\text{ µM}$ no espaço de Disse |
| `aqd049_dual083_perf2` | `kin_perf2_r150` | sim (3000) | `0,049` (Disse) | `true` | Mistura central $S_{\text{in}} = 0,8275$ (`0,064667`, `113,89`, `196,70`) | $pO_2$ PP→PC sob mistura central 75% portal + 25% arterial |
| `aqd049_dual075_perf2` | `kin_perf2_r150` | sim (3000) | `0,049` (Disse) | `true` | Canto inferior $S_{\text{in}} = 0,750$ (`0,054348`, `122,82`, `212,13`) | Robustez metabólica e de serina no canto inferior de oxigenação portal–arterial |
| `aqd049_dual089_perf2` | `kin_perf2_r150` | sim (3000) | `0,049` (Disse) | `true` | Canto superior $S_{\text{in}} = 0,889$ (`0,078186`, `101,20`, `174,78`) | Fechamento da banda propagada $S_{\text{in}} \in [0,750;\, 0,889]$ |

*(Como `aqd049_pnh2` não cria os mesmos 286 hepatócitos do foco que `T5/kin_pnh2_r150` e `AQ/aq050_pnh2`, essa contagem de 286 hepatócitos excluídos a priori na geometria só-tumor é explicitamente declarada conforme o contrato científico.)*

---

## 3. Previsões Numeradas (População, Denominador e Critério Fixados Antes das Corridas)

Valores de pré-voo registrados em `PREFLIGHT_AQD.json` antes da compilação.

- **AQD0 — Paridade com modo desligado (`aqd_par30`, 30 passos):**
  - População: 750 linhas de `ledger.csv` e 30 linhas de `kinetic.csv` contra `tc_t5_perf2` / `T5/kin_perf2_r150`.
  - Critério: diferença máxima absoluta `= 0,0` (`exact_text_match = True`).
- **AQD1 — Zero voxels esvaziados de $O_2$ e zero contorno de `gw` em todos os 6 braços monolíticos:**
  - População: todos os 2.500 voxels × 600 passos nos 6 braços com `o2_monolithic="true"` (incluindo $\phi = 0,049$ e o canto inferior $S_{\text{in}} = 0,750$).
  - Critério: todos os 6 braços completam 600 passos (`rc = 0`) com `o2_drained_voxels == 0` em 100% dos passos (contra `298` em $\phi=1,0$ e `1.884` em $\phi=0,20$ no protocolo `AQ`).
  - *Por que pode falhar:* Se durante o transiente inicial ou após a entrada do tumor no passo 200 algum voxel com 3 hepatócitos + 2 células tumorais exceder o orçamento local da M-matriz $u_{v,\max}^{(O_2)}$ no canto inferior $S_{\text{in}} = 0,750$, o LP será rejeitado com `rc = 42`.
- **AQD2 — Eliminação da deriva de $O_2$ com a fração aquosa (invariância $\phi = 1,000$ vs $\phi = 0,049$):**
  - População: concentração final de $O_2$ no foco (média sobre os 178 voxels tumorais no passo 599, bloco `next` de `states.f64.gz` dividido por `VAQ`) e média tecidual global (2.500 voxels) entre `aqd100_perf2` ($\phi = 1,0$) e `aqd049_perf2` ($\phi = 0,049$, variação de `20,4×` no volume aquoso!).
  - Pré-voo (`PREFLIGHT_AQD.json`): `60,800176 µM` (foco) e `68,283990 µM` (tecido) em ambos.
  - Critério: `|O2_foco(0,049) / O2_foco(1,0) - 1| ≤ 1e-4` (`0,01%`, contra `+6,5%` em $\phi=0,20$ e `+8,4%` em $\phi=0,049$ no esquema Lie+LBP antigo) e concordância com o pré-voo a `≤ 1e-3` relativo.
- **AQD3 — Invariância da serina do foco e do efeito de perda dos hepatócitos ($H_2$) em $\phi = 0,049$ (Espaço de Disse):**
  - População: `serina41_uM` (média nos 41 voxels centrais `F41`, bloco `available` do passo 599, dividido por `VAQ`) em `aqd049_perf2` e `aqd049_pnh2`, comparada a `SCORES_T5.json` (`17,3843795` e `10,7567739 µM`, $H_2 = 6,6276056\text{ µM}$).
  - Critérios:
    1. `|serina41_uM(aqd049_perf2) / 17,3843795 - 1| ≤ 1e-4` e `> 12,8 µM`;
    2. `|serina41_uM(aqd049_pnh2) / 10,7567739 - 1| ≤ 1e-4` e `< 12,8 µM`;
    3. `|H2(0,049) / 6,6276056 - 1| ≤ 1e-4`.
- **AQD4 — Escala física da massa armazenada no espaço de Disse ($\phi = 0,049$):**
  - População: quantidade total de serina e de $O_2$ (em pmol) armazenada nos 41 voxels centrais no passo 599 de `aqd049_perf2` vs `aqd100_perf2`.
  - Critério: razão de quantidades `pmol(1,0) / pmol(0,049)` dentro de `20,408 ± 0,5%` (`1 / 0,049 = 20,40816`), confirmando que o espaço de Disse guarda `20,4×` menos massa mantendo a mesma concentração estacionária.
- **AQD5 — Tensão pericentral de $O_2$ sob mistura fisiológica portal–arterial ($S_{\text{in}} \in [0,750;\, 0,889]$):**
  - População: $pO_2$ venosa média estimada por Hill ($P_{50} = 26,8\text{ mmHg}$, $n = 2,7$) no segmento 0 (`PP`) e no segmento 7 (`PC`) no passo 599 dos braços `aqd049_dual075_perf2`, `aqd049_dual083_perf2` e `aqd049_dual089_perf2`.
  - Pré-voo (`PREFLIGHT_AQD.json`):
    - `dual089` ($S_{\text{in}}=0,889$): `PP = 51,19 mmHg`, `PC = 39,57 mmHg`;
    - `dual083` ($S_{\text{in}}=0,8275$): `PP = 43,81 mmHg`, `PC = 35,41 mmHg`;
    - `dual075` ($S_{\text{in}}=0,750$): `PP = 37,54 mmHg`, `PC = 31,24 mmHg`.
  - Critérios:
    1. Concordância do motor com o pré-voo em `PP` e `PC` dentro de `±0,5 mmHg` nos 3 braços;
    2. A faixa pericentral `PC` sobre o intervalo `[0,750; 0,889]` intercepta a faixa clássica de `30–36 mmHg` (`PC(dual075) ∈ [30,0; 33,0]` e `PC(dual083) ∈ [34,5; 36,5] mmHg`) mantendo `VO2` do órgão inalterado (`43,0–43,5 mL/min`).
- **AQD6 — Insensibilidade metabólica e da serina do foco à dessaturação portal–arterial:**
  - População: consumo total de $O_2$ do lóbulo + tumor e `serina41_uM` nos 3 braços `dual075`, `dual083`, `dual089` comparados a `aqd049_perf2` (`A19`).
  - Critério: variação relativa `≤ 1e-6` tanto no consumo total de $O_2$ quanto em `serina41_uM` em toda a banda $S_{\text{in}} \in [0,750;\, 0,950]$.
  - *Por que pode falhar:* Em `dual075`, o $O_2$ dissolvido tecidual cai de `~60,8 µM` para `~37,9 µM` (`min ~36,1 µM`). Se em algum voxel o teto de captação de $O_2$ da rede MCF7 ou de um grupo de 3 hepatócitos periportais zonados se tornar ativo nessa concentração mais baixa, o consumo de $O_2$ ou os fluxos mudarão!
- **AQD7 — Integridade contratual e de balanço de massa:**
  - Critério: `|ledger_error_pmol| ≤ 1e-9` e `transport_residual_pmol ≤ 1e-10` em todos os 25 campos e passos de todos os braços aceitos; `0` reparos, `0` clipping, `ATPM = 21,6` fixo; `0` arquivos externos ou rastreados modificados.

---

## 4. Se Falhar

- Se **AQD1** ou **AQD6** falhar em `dual075` por rejeição (`rc = 42`) ou ativação de limite de $O_2$: teremos descoberto que, ao combinar volume histológico do espaço de Disse ($\phi = 0,049$) com a extremidade inferior da oxigenação portal ($S_{\text{in}} = 0,75$), o oxigênio **passa a ser localmente limitante**, o que mudaria uma conclusão importante do relatório atual e seria relatado integralmente.
- Se **AQD2** falhar (variação `> 0,01%` em $O_2$ entre $\phi = 1,0$ e $0,049$): significa que o acoplamento entre os outros campos (ex.: transiente de glicerol) ou a LP introduz dependência residual em $\phi$ além da EDO de $O_2$ isolada.

---

## 5. Fora do Escopo

- Alterar `ATPM = 21,6`, `ge`, `gw`, `E`, `P`, `K = 12,8 µM`, `dt = 0,02` ou as redes SBML/MCF7.
- Modificar qualquer arquivo fora de `notebooks/gemini_aq_disse_portal_o2_2026_12_29/`.
- Alegar validação experimental a partir de consistência de balanço de massa.
- Qualquer comando Git de escrita.

---

## 6. Custo Computacional Estimado

Graças ao cache `TumorLP` validado no Protocolo `TC` (speedup `5,25×`):
- Compilação de `native_aqd`: ~25 s.
- `aqd_par30` (30 passos): ~1 min.
- 6 braços de 600 passos (`~15,7–16,0 min` cada, rodados **estritamente 1 por vez**, `~1,07 GB` de RAM cada): **~95 minutos** no total (podendo ser executados em 2 blocos de 3 braços = ~48 min por bloco).
- Espaço em disco em `notebooks/gemini_aq_disse_portal_o2_2026_12_29/runs/`: ~6,5 GB.
