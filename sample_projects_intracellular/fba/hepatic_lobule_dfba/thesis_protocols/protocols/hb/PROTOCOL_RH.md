# Protocolo RH: repetir com o hematócrito corrigido os braços-chave de DS, IL e NU (2026-12-09)

**Por quê.** O protocolo HB corrigiu a oferta de O₂ pela hemoglobina: β de fluxo de 185,58 (Hct 0,421,
ELSA-Brasil, PMC13200561) no lugar de 107,45. Em NH, AP e KT, verificou por corrida que só os campos de O₂
mudam. No capítulo de resultados, a mesma conclusão para DS, IL e NU ainda é **inferência**, porque esses
protocolos usaram o `native_ts2`. Aqui a inferência passa a ser verificada por corrida.

**Motor.** `native_hb`, cópia byte a byte do motor do HB (sha256 bedd6e8a…). A receita (`make_engine.py`,
`main_hb.cpp`, `build.sh`) foi copiada só para registro de procedência; não há recompilação. Nada em
BioFVM/, core/ ou modules/.

**Entradas.** Cada entrada é cópia exata do control.xml de origem, com **duas** linhas alteradas:
1. A linha do `<case>`/`<finite_resource_control>` ganha `o2_buffer_flow="185.58272714080113"` (na
   paridade, `steps="20"` e nenhum atributo novo).
2. Os caminhos de saída (`output=` na mesma linha e `<folder>`) passam a apontar para `runs/` desta pasta.

**Por que o item 2.** No HB, o `<folder>` herdado fez o PhysiCell regravar cells.csv, rules.txt,
detailed_rules.*, cell_rules_parsed.csv e random_seed.txt em `runs/` de NH, AP e KT. O conteúdo ficou
idêntico byte a byte (mesmo md5 da pasta DS, que não foi tocada); só a data mudou. Isso é registrado aqui
e não se repete: a paridade (RH0) testa se o redirecionamento muda algum resultado, e o RH7 testa se alguma
pasta selada foi tocada.

**Braços** (escolha: os braços que sustentam a mensagem de cada protocolo).
- **DS:** D98_E0, D98_Ec, D15_E0 e D15_Ec. Medem o ganho do export em serina plasmática normal (+0,3% no
  original) e no limiar (~15 µM).
- **IL:** N788_q05, o anel máximo com a maior taxa, que não cruza K no original (4,35 µM).
- **NU:**
  - felig_N788, que cruza K no original (20,67 µM);
  - vdPhi_N788, logo abaixo de K (12,75 µM). É o braço mais sensível a qualquer mudança.
- **Paridade, 20 passos, sem o atributo:**
  - PAR20DS_default, comparado a D15_Ec do DS;
  - PAR20NU_default, comparado a felig_N788 do NU.

## Previsões (denominador e população explícitos)

- **RH0. Paridade.** Nos dois braços, o `native_hb` sem o atributo e com a saída redirecionada reproduz
  **byte a byte** os 20 primeiros passos (states, fluxes, vessel) da corrida original do `native_ts2`.
- **RH1. Veredicto de execução.** Os 7 braços completam os 400 passos, como os originais.
- **RH2. Fluxos.**
  - População: todos os 3000 hosts × 225 reações × 400 passos, em cada um dos 7 braços.
  - Métrica: |Δ| / max(1, |original|).
  - Critério: ≤ 1e-9. Isso inclui a troca de O₂, então o consumo de O₂ não muda.
- **RH3. Campos que não são O₂.**
  - Tecido: os 3 blocos de states, 2500 voxels × 24 campos (todos menos O₂), 400 passos.
  - Vaso: vessel, 24 campos × 48 compartimentos, 400 passos.
  - Métrica: |Δ| / max(1, |original|). Critério: ≤ 1e-9.
- **RH4. Serina do foco e veredicto de K.**
  - Métrica: bloco 1, último passo, média nos voxels do foco.
  - Critério: desvio relativo ≤ 1e-9 em cada braço.
  - O veredicto "cruza K = 13 µM" é igual ao original em cada braço (felig_N788 cruza; vdPhi_N788 e
    N788_q05 não).
  - Em consequência, o ganho do export do DS (Ec/E0 − 1, em D98 e em D15) é o mesmo.
- **RH5. O₂ muda como previsto.**
  - Métrica: extração do vaso = 1 − (efluente/entrada em conteúdo), último passo.
  - Em cada braço, a razão extração_RH / extração_original é igual a (1 + β)/(1 + β_F) = 0,5813 ± 0,010.
    Isso vale se o consumo não mudar (RH2), porque a entrega cresce pelo fator 1,7204.
  - A razão de O₂ no tecido PC/PP sobe em relação ao original em cada braço.
- **RH6. Balanço.** Erro do livro-razão ≤ 1e-9 pmol nos 7 braços.
- **RH7. Pastas seladas intactas.**
  - Antes das corridas, `snapshot_sealed.py` fotografa mtime e tamanho dos 596 arquivos de DS, IL e NU.
  - Depois, nenhum deles muda.

**Incerteza declarada.** Baixa para RH2–RH4: no HB, o O₂ nunca limitou, e PD mostrou que só a amônia limita.
Se algum fluxo mudar, o O₂ estava ativo em algum LP desses protocolos, e isso será relatado como achado,
não corrigido.

## Fora do escopo

Mudar qualquer entrada além do β de fluxo do O₂ e dos caminhos de saída; reparo de estoques, concentrações
ou fluxos; relaxar o ATP; remover hosts; tocar em BioFVM/, core/ ou modules/; alegar validação; commit ou
push. Se RH0 falhar, nenhuma corrida de 400 passos é interpretada.
