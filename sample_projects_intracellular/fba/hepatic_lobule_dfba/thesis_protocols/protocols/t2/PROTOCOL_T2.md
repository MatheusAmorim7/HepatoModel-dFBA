# Protocolo T2: tumor com rede metabólica MCF7 dentro do lóbulo (fase 2 do agente tumoral, 2026-12-10)

**Decisões do pesquisador (2026-12-10):**
1. **Objetivo do tumor:** L1, com a secreção de lactato fixada no valor medido (0,19374 mmol/gDW/h). Isso
   força o Warburg observado.
2. **Eixos:** tamanho do foco (raio de 75 e de 150 µm) × vascularização (perfundido e avascular) ×
   serina plasmática (felig_N788 com serina de entrada 0 e anel induzido; D98_Ec com serina de 98 µM e
   export em todos os hosts).
3. **Serina pela rede tumoral:** sai a lei de Michaelis-Menten fixa e entra o teto medido do MCF7,
   multiplicado por C/(K + C), com K = 12,8 µM, o mesmo do KT.
4. **Braço avascular:** os voxels do foco começam só com tumor, e os hepatócitos desses voxels **não são
   criados**. É geometria fixada antes da corrida, autorizada explicitamente (exceção única à regra de
   não remover hosts).
5. **Glicose plasmática de 5,4 mM na entrada.** Fonte: Honka et al. 2025, J Endocr Soc, PMC12086998,
   mediana de jejum em 120 adultos. Antes era 0, e o foco só via a glicose exportada pelo fígado
   (0,79 mM).

**Motor `native_t2`** = `native_hb` + patches com âncoras afirmadas (`make_engine.py`):
- **Transporte.** `vascular_t2.h` é uma cópia local com multiplicador de parede w por voxel. Com w = 1 em
  todo voxel, cada operação reduz exatamente à original.
- **Número de hosts e de voxels ocupados** lidos do `<case>`; os padrões 3000 e 1884 ficam iguais.
- **`<tumor_network>`.** A rede MCF7 (`mcf7_base.lp.txt`, compilada da versão "from source" ba51cc0f)
  é resolvida por voxel tumoral, a cada passo, a partir de `start_step`, antes da LP dos hepatócitos.
  - Objetivo L1 (mín Σ|v|); lactato fixo.
  - Captação de cada campo mapeado limitada pelo estoque do tecido do voxel, com a mesma reserva dos
    hosts e sem reparo.
  - Sem acesso ao pool do vaso, como o sumidouro antigo.
  - LP inviável → rejeição `tumor_LP_infeasible`. Sem relaxar nada.
- **Pool local do vaso** multiplicado por w; tecido negativo num voxel avascular → falha.
- Nada em BioFVM/, core/, modules/ nem em src/ do projeto.

**Parâmetros declarados (hipóteses, não ajustados):**
- Massa seca de 0,2 ng/célula e volume de 2 pL (Zielinski).
- Células tumorais por voxel de 8000 µm³:
  - 2 no braço perfundido, porque dividem o voxel com hepatócitos (φ = 0,5);
  - 4 no avascular, só tumor (φ = 1).
- Tumor ligado no passo 200 (4 min de aquecimento do lóbulo, porque no passo 0 o tecido não tem glicose
  nem serina) e 600 passos no total.
- **17 trocas mapeadas a campos do lóbulo:** O₂, glicose, lactato, serina, glutamina, glutamato, NH₄,
  alanina, aspartato, asparagina, tirosina, fenilalanina, glicina, arginina, ornitina, ureia e CO₂.
- **Não mapeadas:** aminoácidos essenciais (Ile, Leu, Lys, Thr, Trp, Val), Pro, colina, íons, H₂O, Pi,
  citrato e malato. Seguem os limites medidos do arquivo, sem estoque. É uma hipótese: vêm do plasma,
  fora dos 25 campos.
- O tumor não prolifera: o fluxo de biomassa é só demanda.
- O foco de 150 µm é o disco de raio 7,5 voxels em torno do centróide do foco de 41 voxels: 178 voxels,
  contendo os 41.

**Braços.**
- PAR20_t2: felig_N788_hb do RH, só com os caminhos redirecionados, 20 passos.
- fel_glc_ctrl: felig_N788_hb + glicose 5,4 mM, com o sumidouro antigo, 400 passos.
- 8 braços tumorais, {fel, d98} × {perf, avas} × {r075, r150}, 600 passos:

| Braço | Hosts | Hosts não criados |
|---|---|---|
| perf (perfundido) | 3000 | 0 |
| avas r075 | 2933 | 67 |
| avas r150 | 2714 | 286 |

## Previsões (denominador e população explícitos)

- **T2-0. Paridade.**
  - O `native_t2` com a entrada do RH (sem `<tumor_network>`, sem hosts/occupied, w = 1) reproduz **byte
    a byte** os 20 primeiros passos (states, fluxes, vessel) de RH felig_N788_hb.
- **T2-1. A glicose plasmática não muda os hepatócitos.**
  - Comparação: fel_glc_ctrl contra RH felig_N788_hb, 400 passos.
  - Fluxos dos 3000 hosts × 225 reações: |Δ|/max(1, |orig|) ≤ 1e-9.
  - Todos os campos menos a glicose, no tecido (3 blocos) e no vaso: mesmo critério.
  - A glicose do foco, no último passo, é maior que no RH.
  - Motivo: a exportação de glicose é uma tarefa fixa dos hosts.
- **T2-2. Execução.** Os 8 braços tumorais completam os 600 passos, sem nenhuma rejeição.
- **T2-3. Réplica offline da LP tumoral.**
  - Onde: fel_perf_r075 e fel_avas_r150, no passo 200 (primeiro ativo).
  - Como: para os 3 primeiros voxels tumorais, os limites são reconstruídos do bloco `available` do
    passo 200 (`tumor_offline.py`, scipy/HiGHS).
  - Critério: o objetivo L1 é igual ao do motor com |Δ|/|obj| ≤ 1e-6.
- **T2-4. O₂ no foco perfundido.**
  - Métrica: O₂ dissolvido médio nos voxels do foco, no último passo.
  - Critério: em fel_perf_r075 e fel_perf_r150, a queda contra fel_glc_ctrl (mesmos voxels, último
    passo) é ≤ 5 µM.
- **T2-5. O₂ no foco avascular.**
  - fel_avas_r075: O₂ médio no foco ≥ 40 µM.
  - fel_avas_r150: O₂ mínimo no foco entre 5 e 35 µM, ou seja, centro perto da hipóxia mas viável.
  - Incerteza declarada: alta. A estimativa linear do TO (queda ∝ raio²) dá ~15 µM no centro.
- **T2-6. Serina no foco** (média nos 41 voxels do foco original, último passo).
  - fel_perf_r075 > 20,67 µM (RH felig_N788_hb).
  - d98_perf_r075 > 114,47 µM (RH D98_Ec_hb).
  - Motivo: a rede MCF7 retira menos serina por voxel do que o sumidouro de PDAC.
  - Além disso, fel_avas_r075 < fel_perf_r075, porque o foco avascular não tem vaso nem os hepatócitos
    exportadores do anel.
- **T2-7. A serina do tumor limita no regime de serina baixa.**
  - fel_perf_r075: em ≥ 95% dos voxel-passos ativos, a captação de serina está no teto
    (MM × medido, |Δ| ≤ 1e-9).
  - d98_perf_r075: em ≤ 5% dos voxel-passos ativos. Incerteza declarada: média, porque a glicina do
    tecido é 0 e a rede pode precisar de serina extra para fazê-la.
- **T2-8. Balanço e procedência.**
  - Erro do livro-razão ≤ 1e-9 pmol em todos os braços aceitos.
  - Nenhum arquivo das pastas RH, HB e TO alterado (mtime e tamanho).

## Fora do escopo

- Ajustar φ, células por voxel, start_step, K ou qualquer limite da rede depois de ver resultados.
- Reparos, relaxar ATP, remover hosts durante a corrida (só a geometria a priori do braço avascular).
- Tocar em BioFVM/, core/ ou modules/; alegar validação; commit ou push.
- Se T2-0 falhar, nenhuma corrida tumoral é interpretada.

## Versão 2 (2026-12-11): T2-0 falhou na versão 1, e o motor foi corrigido antes de qualquer interpretação

- **Resultado da v1.** Na primeira execução (registro `tumour-network-mcf7-lobule-2026-12-10`, motor
  sha256 3758cf85…), o **T2-0 FALHOU**.
  - Os fluxes ficaram idênticos byte a byte.
  - States e vessel diferiram no último bit: no máximo 2,3e-17 em valor absoluto e 1,1e-14 em valor
    relativo, já no transporte do passo 0.
- **Causa.** Contração FMA do compilador (-O3 -march=native). O fator `*w[i]` acrescentado ao fim dos
  produtos mudou o arredondamento intermediário.
- **O que foi feito com a v1.** Pela regra do protocolo, nenhuma corrida da v1 foi interpretada. Todas
  foram interrompidas (o controle e 4 braços estavam no início) e arquivadas em `runs_v1_parity_failed/`.
- **Correção na v2.** `vascular_t2.h` usa a condutância efetiva por voxel gwi[i] = gw·w[i], com a mesma
  estrutura de cada expressão original (só gw → gwi[i] onde o índice é de voxel).
  - A matemática não muda: S[k,l] −= Σ gwi[i]·gw·W_il, com W_l = T⁻¹(w∘1_l).
- **Previsões.** T2-0..T2-8 ficam **iguais**, sem nenhuma alteração de critério. A v2 é registrada como
  decisão nova antes de rodar.
