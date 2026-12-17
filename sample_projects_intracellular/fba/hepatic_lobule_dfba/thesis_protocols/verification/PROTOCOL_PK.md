# Protocolo PK — verificação de portabilidade do pacote de reprodução (2026-12-16)

**Não é uma pergunta científica nova.** O pedido do pesquisador foi: *"preparar para mim fazer o push … que uma pessoa que tem o
PhysiCell-dFBA pudesse reproduzir nosso modelo e, se possível, no Colab somente"*. O pacote a verificar fica em
`sample_projects_intracellular/fba/hepatic_lobule_dfba/thesis_protocols/` (pasta rastreável pelo Git; **eu não faço nenhuma operação de Git**).
Este protocolo só mede se o pacote portátil **reproduz** o que já foi executado com os motores selados.

## O que é executado (tudo em pasta nova, fora das pastas seladas)
- **R1** compilar o motor `t3` portado (includes relativos) com a receita portátil do pacote, para a pasta `build/` deste protocolo.
- **R2** o braço `sx_r075_E100` do SX, com `steps` truncado a **212** (o tumor entra no passo 200, logo o caminho do tumor é exercido), usando a
  entrada *materializada* a partir do pacote.
- **R3** o braço `C3_s3_k15` da zonação enzimática (HC), truncado a **30** passos (sem tumor, mesmo motor).
- **R4** compilar (só compilar) os motores `ts2`, `hb` e `kt` portados.
- **R5** ida e volta (sem executar o motor): materializar cada entrada do pacote com as raízes originais e comparar byte a byte com a original.

Motor original: `native_t3` sha256 `c53a3364831bf31626c6b210bcace6354f843212db5f5da6616b32d0efec068b` (selado; **não é alterado nem religado**).

## Previsões (fixadas ANTES de qualquer execução)
- **PK-1 (fonte portada).** Cada `main_*.cpp` portado difere do original selado **somente** em linhas `#include "<caminho local>…"`
  (as outras linhas são idênticas). Passa se o conjunto de linhas diferentes for exatamente o das linhas de include absolutas.
- **PK-2 (compilação t3).** `build_engine.sh t3` termina com rc 0 e gera o binário. *Informativo, sem critério:* se o sha256 do binário for igual
  ao de `native_t3` original, o código é idêntico bit a bit; se for diferente, **PK-3 e PK-4 decidem**. Espero igualdade (sem `-g`, e a receita original
  já foi verificada byte a byte para o `ts2`), mas não a exijo.
- **PK-3 (SX, 212 passos).** Para os passos 0–211, `ledger.csv` e `kinetic.csv` são **idênticos** aos da corrida de referência
  `sx_r075_E100` (diferença relativa máxima ≤ 1e-12 em todas as colunas numéricas) e a média de serina dos 41 voxels do foco no passo 211,
  lida de `states.f64.gz`, coincide com a da referência (|rel| ≤ 1e-12). Número de passos aceitos = 212, sem rejeição.
- **PK-4 (HC, 30 passos).** O mesmo critério de PK-3 para `ledger.csv` (passos 0–29) do braço `C3_s3_k15`.
- **PK-5 (compilação ts2/hb/kt).** Os três compilam com rc 0. *Informativo:* sha256 igual ou diferente do binário original. **Não verifico o
  comportamento destes três motores**; isso fica declarado como não verificado.
- **PK-6 (ida e volta).** 56 de 56 entradas (`control.xml`) e todas as `cells.csv` voltam **byte a byte** ao original quando materializadas com as
  raízes originais.
- **PK-7 (higiene).** Nenhum arquivo do pacote contém `<caminho local>`, `<omitido>`, `<provedor de e-mail>`, nem outro endereço de e-mail.
- **PK-8 (tamanho).** Pacote ≤ 40 MB no total e nenhum arquivo > 5 MB (limite do GitHub é 100 MB por arquivo).
- **PK-9 (integridade).** Nenhum arquivo das pastas seladas (T2–T5, RH, HB, TO, HC, ZU, NU, KT, SX, PF) muda de mtime ou tamanho; nenhum arquivo
  rastreado pelo Git é alterado (apenas arquivos novos).

## Fora de escopo
Alterar motor, parâmetros, passos das corridas oficiais ou resultados; reparar estoque/fluxo; relaxar ATP; remover hospedeiros; tocar em `BioFVM/`,
`core/`, `modules/` ou no `src/` do projeto; reproduzir corridas completas (30–60 min por braço); testar no Colab (não há Colab aqui); qualquer
alegação de calibração ou validação; commit, push ou `git add`.

## O que este protocolo NÃO consegue afirmar (declarado antes)
1. Que o notebook funciona **no Colab** (só pode ser testado lá; aqui o ambiente é Ubuntu/WSL2).
2. Que os motores `ts2`, `hb` e `kt` reproduzem os resultados de ureia/O₂ (só compilação).
3. Que uma corrida de 600 passos reproduz o resultado inteiro; só a coincidência do prefixo de 212 passos (SX) e 30 passos (HC).

---
## Emenda A1 (2026-12-16, **antes de pontuar qualquer item**; a execução R2 do SX ainda estava em curso e nenhuma pontuação havia sido calculada)
Ao cruzar as afirmações do artigo com o conteúdo do pacote, faltavam os protocolos de onde vêm: a primeira frase do foco (serina 21,3 → 12,1 µM, **T2**), as rejeições
da ureia da Tabela 1 (**NH**, carga alta) e o orçamento de nitrogênio arteriovenoso (**AP**), e a afirmação de que mais oxigênio não muda veredictos (**HBF**, correção do hematócrito).
- O pacote passa a ter **14 protocolos e 92 braços** (antes 10 e 56): acrescenta `t2` (motor `t2`, 9 braços), `nh` (motor `ts2`, 6), `ap` (motor `kt`, 7) e `hbf` (motor `hb`, 14).
- O motor `t2` entra em PK-1 (diferença só em includes absolutos) e em PK-5 (somente compilação; comportamento **não** verificado).
- **PK-6** passa de 56 para **92** entradas na ida e volta. **PK-7, PK-8 e PK-9 não mudam**, inclusive o limite de 40 MB: se o pacote ampliado o ultrapassar, PK-8 é **relatado como falha**.
- Nenhuma corrida nova além da compilação do motor `t2`. Critérios de PK-3 e PK-4 intactos.

**Correção aritmética da emenda A1 (ainda antes de pontuar):** o T2 tem **10** braços, não 9; o pacote ampliado tem **93** braços em 14 protocolos, e PK-6 passa a exigir **93** entradas
(não 92). Também surgiu, ao montar, 1 entrada (`hbf/FEL_U021_hb`) cujo `output=` apontava para a pasta de saída do protocolo AP (cópia que não foi redirecionada; o motor usa a pasta
passada na linha de comando). Ela é guardada com o marcador `@OUT_FOREIGN@` e a ida e volta continua exigida byte a byte com o caminho original.
