# Protocolo T3: separar vaso de hepatócitos e forçar o O₂ de esferoide (2026-12-11)

**Decisões do pesquisador (2026-12-11):**
1. **Desconfundimento:** "Perfundido só-tumor".
   - O foco mantém o vaso (w = 1), mas começa só com tumor: 4 células/voxel e os hepatócitos desses
     voxels não criados (67 em r075 e 286 em r150), como no braço avascular.
   - **Isso estende ao braço pnh a exceção à regra de não remover hosts.** É geometria a priori e a
     contagem fica declarada.
2. **OCR de esferoide:** "Motor com dt 0,005".

**Por que não o braço "sem parede com hepatócitos" (registrado antes de rodar).** O motor só deixa cada
consumidor tirar, por passo, o O₂ que está no próprio voxel. Os hepatócitos consomem ~47 µM por passo
com dt = 0,02. Sem vaso, ficariam inviáveis por esse artefato de dt, e não por biologia.

**Mesma limitação para forçar o OCR.**
- Com dt = 0,02, o tumor a 1,17 mmol/gDW/h precisa de ≥ 39 µM no voxel por passo. Confirmei offline: no
  centro do foco T2 avas r150 (23 µM) a LP forçada fica inviável.
- Com dt = 0,005, o limiar cai a ~10 µM.
- Esse resultado do T2 também mostra que o centro do avas r150 do T2 (23 µM) estava a ~5 µM do limiar
  de inviabilidade por estoque (17,7 µM para o mínimo de O₂ da rede, 0,53). O braço `fel_avas_r075_dt005`
  mede a sensibilidade a dt.

**Motor `native_t3`** = `native_t2` + `o2_forced_mmol_gDW_h` opcional no `<tumor_network>`.
- **Lei:** antes do solve, r = min(OCR, cap), em que cap = (estoque − reserva)/per é o mesmo limite de
  estoque já usado. A captação fica forçada a ≥ r (v_O₂ ≤ −r).
- É a lei de ordem zero de Grimes (2014), com esgotamento. É um limite antes da otimização, nunca um
  reparo depois.
- **OCR = 1,95 mM/min × 60 / (100 g DW/L) = 1,17 mmol/gDW/h** (φ = 1; 0,2 ng em 2 pL por célula; 4
  células = 8 pL = voxel).
- Offline: a rede com lactato fixo é viável a 1,17 nos voxels do T2 avas r075 (51–57 µM), em dt 0,02 e
  em 0,005.
- **Sem o atributo, o ramo novo nunca executa.**

**Braços** (entradas derivadas do T2 v2 por `make_inputs_t3.py`):

| Braço | Origem T2 | Mudança | dt | Passos (tumor a partir de) |
|---|---|---|---|---|
| PAR_t3 | fel_perf_r075 | só 220 passos | 0,02 | 220 (200) |
| fel/d98_pnh_r075, fel/d98_pnh_r150 | *_avas_* | sem `<wall_off>` | 0,02 | 600 (200) |
| fel_avas_r075_dt005 | fel_avas_r075 | dt | 0,005 | 1600 (800) = 8 min |
| fel_avas_r075_ocr | fel_avas_r075 | dt + O₂ forçado | 0,005 | 1600 (800) |
| fel_avas_r150_ocr | fel_avas_r150 | dt + O₂ forçado | 0,005 | 1600 (800) |

## Previsões

- **T3-0. Paridade.** PAR_t3 (`native_t3`) é idêntico byte a byte aos 220 primeiros passos do T2 v2
  fel_perf_r075 (states, fluxes, vessel) e aos 20 primeiros passos de `tumor_fluxes`.
- **T3-1. Execução.**
  - Os 4 braços pnh completam 600 passos.
  - fel_avas_r075_dt005 e fel_avas_r075_ocr completam 1600.
- **T3-2. OCR no foco de 150 µm.**
  - Previsão: fel_avas_r150_ocr é **rejeitado** com `tumor_LP_infeasible`, depois do passo 800.
  - Motivo: núcleo anóxico. A fórmula de Grimes em 2D dá r_l = √(4Dc₀/a) ≈ 149 µm com 62 µM na borda,
    abaixo do raio de 150 µm, e a borda real está abaixo de 62 µM. A rede (lactato fixo) não atinge seu
    mínimo de O₂.
  - Se completar, o O₂ mínimo no foco fica < 5 µM.
  - Incerteza: média (rede 2D em voxels; L1 acima do mínimo).
- **T3-3. OCR no foco de 75 µm.** fel_avas_r075_ocr completa.
  - O₂ médio no foco (último passo) entre 40 e 52 µM. A queda adicional contra fel_avas_r075_dt005 fica
    entre 4 e 12 µM (consumo cerca de 2×).
  - O₂ mínimo ≥ 30 µM.
- **T3-4. Sensibilidade a dt.**
  - Comparação: fel_avas_r075_dt005 no passo 1600 contra o T2 fel_avas_r075 no passo 400 (os dois a
    8 min físicos).
  - O₂ médio no foco: |Δ| ≤ 2%. Serina nos 41 voxels: |Δ| ≤ 2%.
- **T3-5. Desconfundimento** (serina nos 41 voxels centrais, último passo).
  - f_vaso = (S_pnh − S_avas)/(S_perf − S_avas), com os valores do T2: fel r150 21,26 (perf) e
    12,10 µM (avas).
  - Previsão: **f_vaso ≥ 0,5 em fel r150**, ou seja, o vaso explica a maior parte da perda.
  - d98_pnh_r150 fica entre 111,1 e 116,6 µM.
  - Ressalva declarada: pnh contra perf difere também em 4 contra 2 células/voxel. Só pnh contra avas é
    limpo (efeito puro do vaso).
- **T3-6. O₂ no foco pnh.** O O₂ mínimo nos voxels tumorais dos 4 braços pnh fica ≥ 55 µM (perfundido,
  sem hepatócitos no foco).
- **T3-7. Réplica offline da LP forçada.**
  - Onde: fel_avas_r075_ocr no passo 800.
  - Para 3 voxels, a LP L1 com r = min(1,17, cap) reproduz o objetivo do motor com |Δ|/obj ≤ 1e-6.
- **T3-8. Balanço e procedência.** Livro-razão ≤ 1e-9 pmol nos braços aceitos. Nenhum arquivo de T2, RH,
  HB ou TO alterado.

## Fora do escopo

- Ajustar OCR, células/voxel, φ, dt ou passos depois de ver resultados.
- Regra de necrose. Uma rejeição em T3-2 é o resultado, não algo a contornar.
- Reparos; relaxar ATP; tocar em BioFVM/, core/ ou modules/; alegar validação; commit ou push.
- Se T3-0 falhar, nenhuma corrida é interpretada.
