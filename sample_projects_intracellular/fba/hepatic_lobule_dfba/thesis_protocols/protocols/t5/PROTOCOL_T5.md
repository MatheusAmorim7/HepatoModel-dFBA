# Protocolo T5: o fatorial do T4 sob a lei cinética de serina (2026-12-11)

**Motivação.**
- O T4 (6/6) atribuiu 92% da queda de serina no foco sem hepatócitos à perda dos exportadores, mas com a
  troca dos hosts como **tarefa fixa** (RH).
- Sob a lei cinética do KT (J = E − P·C), os vizinhos exportam mais e captam menos quando a serina cai, o
  que poderia compensar a perda.

**Decisão do pesquisador (2026-12-11):** "Ok, pode ser", sobre repetir o fatorial com a lei cinética da
seção 5.

**Braços** (`make_inputs_t5.py`, só r150, felig). São os 4 cantos do fatorial:

| Braço | Origem |
|---|---|
| kin_perf2 | T2 fel_perf_r150 |
| kin_perf4 | T4 fel_perf4_r150 |
| kin_pnh2 | T4 fel_pnh2_r150 |
| kin_pnh4 | T3 fel_pnh_r150 |

Edições, todas afirmadas no script:
1. Campo de serina com `uptake="true"`, como no KT.
2. `serine_task` removido de todos os perfis.
3. Bloco `<kinetic_exchange>`:
   - E = 0,2241, o valor exato da tarefa fixa, nos mesmos exportadores (788 em perf e 502 em pnh);
   - E = 0 nos demais hosts;
   - P = 0,82629 (KT, extração de Felig) em todos.
   - Com isso, a única mudança é a lei.

Motor `native_t3`, o mesmo sha do T3/T4 (a lei cinética já existe nele). dt 0,02, 600 passos, tumor no
passo 200. Hosts: 3000 em perf e 2714 em pnh, com os 286 não criados da exclusão a priori já autorizada.

**Pré-voo** (`preflight_t5.py`, `PREFLIGHT_T5.json`):
- É a réplica do T4, validada a 1e-13, com J = E − P·C por host. A versão cinética da réplica foi validada
  no KT1.
- Serina nos 41 voxels centrais: kin_perf2 17,3844, kin_perf4 16,7539, kin_pnh2 10,7568, kin_pnh4 10,2474 µM.
- Fração H = 0,920 com P = 0,826; 0,919 com P = 0,552 e 0,921 com P = 1,144 (banda só na réplica).

## Previsões

- **T5-0. Motor:** sha256 de `native_t3` idêntico ao do T3.
- **T5-1. Execução:** os 4 braços completam 600 passos.
  - Incerteza: média. É a primeira vez que a lei cinética roda junto com a rede tumoral e com `uptake`
    de serina nos hosts do lóbulo felig.
- **T5-2. Serina = réplica:** serina nos 41 voxels centrais, último passo, |rel| ≤ 1e-6 contra o pré-voo.
- **T5-3. A decomposição não depende da lei:**
  - fração H ≥ 0,85 e |I| ≤ 0,5 µM;
  - |fração H(T5) − fração H(T4) = 0,917| ≤ 0,03.
- **T5-4. A tarefa fixa superestima a serina do foco:**
  - razão fel_perf_r150 (T2, fixa) / kin_perf2 entre 1,18 e 1,26 (réplica 1,223);
  - é a mesma direção e ordem do KT5 (20–24%).
- **T5-5. Integridade:**
  - livro-razão ≤ 1e-9 pmol;
  - nenhum arquivo de T2, T3, T4, RH, HB ou TO alterado (mtime e tamanho).

## Fora do escopo

- Ajustar E, P, células/voxel ou passos depois dos resultados.
- Reparos; relaxar ATP; remover hosts durante a corrida.
- Tocar em BioFVM/, core/ ou modules/; alegar validação; commit ou push.
