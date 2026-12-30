# Protocolo KT — a troca de serina do hepatócito como lei cinética, não como tarefa fixada

Pasta: `notebooks/lobule_serine_kinetic_exchange_2026_12_08`. Registrado antes de rodar.
Decisão: `kinetic-serine-exchange-2026-12-08`.

## Por que este protocolo existe

O protocolo ZU terminou com um erro de desenho meu: a tarefa de serina era fixada
(`lower=upper=0,141` nos 788 hospedeiros do anel), então **todo braço aceito devolveu
exatamente 12,754 µM e 49,9% da demanda do tumor**, até a terceira casa, qualquer que fosse
o perfil zonal. Três das dez previsões (ZU1, ZU3, ZU7) ficaram inavaliáveis por isso.
O projeto já sabia que o fluxo de serina do hepatócito era imposto e não emergente
(protocolo IL: "a captação é imposta pelo teto, não emergente"); eu não apliquei ao desenhar.

Consequência registrada: **o modelo respondia "o fígado SUSTENTA X?", nunca "QUANTO ele faz?"**
— e a pergunta da tese é de magnitude. Este protocolo troca a tarefa fixada por uma lei.

## A lei

Por hospedeiro `c`, a cada passo, antes do LP conjunto:

```
J_c = E_c − P · C(voxel de c)          [unidades de fluxo; J>0 exporta, J<0 capta]
```

`C` é a concentração **pós-transporte** no voxel, a mesma que o sumidouro tumoral enxerga
(bloco 1 de `states.f64`, convenção de todos os protocolos anteriores). `J_c` entra no LP como
`lower=upper=J_c`. Se o LP não sustenta, **rejeição atômica rc=42, sem reparo**.

### Por que linear

Km aparente da serina em hepatócitos isolados de rato: **3–5 mM** (Joseph, Bradford & McGivan,
*Biochem J* 176:827, 1978 — faixa conjunta de alanina/serina/glutamina, 37 °C, ratos em jejum;
lido do resumo no PMC, texto completo só em imagem). Com C de plasma 0,03–0,13 mM,
**C/Km = 0,006–0,043**, isto é, primeira ordem. A lei linear não é simplificação de conveniência:
é o regime em que a medida põe o sistema.

**Limites:** Km de rato, não humano; não é específico da serina; e a faixa é do resumo, não da tabela.

### Como P foi calibrado

Pela **fração de extração**, grandeza adimensional e medida, não por um Vmax inventado.
Felig, Owen, Wahren & Cahill, *J Clin Invest* 48:584 (1969), Tabela V, pós-absortivo N=5
(extraído do PDF nesta sessão): serina arterial **128,8 ± 8,7 µmol/L**, diferença
artério-hepático-venosa **31,5 ± 8,3 µmol/L**, P<0,01. Extração = **24,5%** (banda do SEM 18,0–30,9%).

P é ajustado por bisseção na própria perfusão do modelo até reproduzir essa extração, com E=0 e
sem tumor, entrada 0,1288 mM. Resultado: **P = 0,826 unidades/(host·mM)**, banda 0,552–1,144.
Captação por hospedeiro no arterial de Felig: **0,0826 unidades**.

> Verificação independente: o projeto já tinha derivado 0,070 unidades/host da mesma fonte por
> outro caminho (A-V × fluxo ÷ fator de unidade). Os dois valores diferem 18%.

**Limite que precisa estar na tese:** cateterismo de veia hepática mede o leito **esplâncnico**,
intestino incluído. Atribuir toda a extração ao hepatócito é um **limite superior de P**. Isso é
conservador para a hipótese: P maior significa que o fígado reabsorve mais e alimentar o tumor
fica mais **difícil**. O protocolo roda a banda inteira no pré-voo.

### Capacidade de exportação E

0 fora do anel induzido. Dentro, a faixa medida in vitro de Ganguly et al. 2026:
**0,003–0,016 unidades/célula** (densidade celular não publicada no artigo).
Anel = N788, os 788 hepatócitos que correspondem à extensão medida da indução (244 µm).

## Motor

`native_kt`, gerado de `main_ts2.cpp` do ZU por substituições exatas e verificadas
(`make_engine.py`; cada âncora tem de ocorrer exatamente uma vez). Duas mudanças:

1. Bloco `<kinetic_exchange>` lido depois de todo o setup de limites, e `J_c` recalculado a cada
   passo a partir de `available`, exatamente onde o sumidouro tumoral já lia a mesma grandeza.
2. `cache.h` → `cache_kt.h`: o cache morno do Clp exigia limites **imutáveis**
   (`Cache_fixed_membership_and_bounds_required`). Agora aceita mudança de limite **apenas** na
   coluna cinética declarada, por `setColumnBounds`, e **falha** em qualquer outra
   (`Cache_bound_change_outside_kinetic_column`). Nenhum outro certificado foi afrouxado.

**BioFVM/, core/ e modules/ não foram tocados** — a receita liga contra os `.o` já existentes.
A receita (`build.sh`) foi verificada: aplicada ao `main_ts2.cpp` do ZU, **reproduz o `native_ts2`
do ZU byte a byte**.

## Réplica offline

`replica.py` reproduz o transporte de um campo (`vascular.h`), o sumidouro tumoral e a troca
imposta, fora do motor. Validada contra **5 corridas de 2 protocolos** (ZU `NAGS_on`, `ASS1_060`;
DS `D98_E0`, `D15_E0`, `D98_Ec`): concordância **≤ 2e-16 pmol** nos dois instantâneos, e
reproduz o 12,754 µM do ZU em 12,7537. Serve de pré-voo porque, com a troca imposta, o campo de
serina não depende da solução do LP. **Não prevê viabilidade** — só o motor decide isso.

## Braços (6)

Todos: 400 passos, ureia uniforme 0,45 (o único nível que o motor sustenta com exportação,
protocolo NH), **g = 2,4818 idêntico em todos** (isola E do fator de nitrogênio), tumor de
60 células no foco pericentral, Km 0,0128 mM.

| braço | entrada de serina | E | o que é |
|---|---|---|---|
| `N_E0`   | 0,0982 mM | 0       | dieta normal, sem indução |
| `N_Em`   | 0,0982 mM | 0,016   | dieta normal, topo da capacidade medida |
| `S_E0`   | 0         | 0       | −SG, sem indução — **referência casada** |
| `S_Em`   | 0         | 0,016   | −SG, topo da capacidade medida |
| `S_E141` | 0         | 0,141   | −SG, casado com a tarefa fixada do ZU |
| `S_Ex`   | 0         | 0,1709  | −SG, capacidade de cruzamento do pré-voo |

Lição do NH7 aplicada: a referência casada (`S_E0`) está no braço **mais** provável de completar,
não no menos.

## Previsões registradas

**KT0 — precondição, VERIFICADA ANTES DO REGISTRO (não pontua como previsão).**
`native_kt` sem o bloco `<kinetic_exchange>`, sobre a entrada `ASS1_060` do ZU em 20 passos,
reproduz o `native_ts2` do ZU byte a byte. Verificado em 2026-12-08: 10 de 12 arquivos idênticos;
os dois que diferem são `profile.json` (tempo) e `summary.json` (`peak_RSS_kB` 1038824 vs 1038744).

**KT1.** A réplica prevê a serina pós-transporte do foco em todo braço aceito com erro
≤ 1e-9 pmol (nas 5 corridas anteriores foi ≤ 2e-16).

**KT2.** Os 6 braços completam 400 passos com rc=0. A captação forçada de 0,064 unidades/host em
`N_E0` é viável (o IL já achou 0,070 viável), e E=0,1709 está 71% abaixo do menor teto por
hospedeiro do NV (0,59 pericentral).

**KT3.** Serina no foco, em µM, dentro de ±2% do pré-voo: `N_E0` 73,06 · `N_Em` 74,34 ·
`S_E0` 0,000 · `S_Em` 1,127 · `S_E141` 10,454 · `S_Ex` 12,761.

**KT4 — a resposta de magnitude.** `S_Em` **não** cruza K=12,76 µM (chega a 8,8% dele);
`S_Ex` cruza. A capacidade necessária é **0,161–0,182 unidades/host** na banda inteira de P,
isto é **10,1–11,4× o topo da faixa medida in vitro**. Previsão de falseamento: se o motor
aceitar `S_Em` com foco ≥ 12,76 µM, KT4 está errada.

**KT5 — o custo do meu erro de desenho, quantificado.** `S_E141`, cinético e casado com a tarefa
fixada do ZU, dá 10,454 µM contra os 12,754 µM do ZU. A tarefa fixada **superestimava em
20–24%**, porque ignorava a captação medida dos outros hepatócitos.

**KT6 — heterogeneidade emergente.** Em `N_E0` a captação por hospedeiro cai monotonicamente de
periportal (seg 0) a pericentral (seg 7), com razão seg0/seg7 em **1,04–1,08** (pré-voo 1,0588).
Com a tarefa fixada essa dispersão era **exatamente zero por construção**.

**KT7 — o hepatócito induzido na dieta normal.** Em `N_Em` o fluxo líquido médio do anel é
**negativo**, entre −0,049 e −0,044 (pré-voo −0,0462): no plasma normal, a capacidade medida de
exportação **não** transforma o hepatócito em exportador líquido, porque a captação medida é maior.

**KT8 — custo marginal com referência casada.** `S_Em` contra `S_E0` (mesmo g, mesma ureia, só E
difere): lactato por serina exportada = 1,000 ± 0,005 e O₂ por serina 0,61 ± 0,02, como em DS8 e ZU6.

**KT9 — integridade.** Erro de balanço ≤ 1e-9 pmol por campo e por passo em todo braço aceito;
3000 hospedeiros do começo ao fim; nenhum reparo de estoque ou fluxo. Se houver rejeição, o campo
mais esgotado no voxel que falhou é oxigênio ou amônia (assinatura do protocolo VO).

## Fora de escopo

Reparo de estoque, concentração ou fluxo; afrouxamento de ATP; descarte de hospedeiros para obter
viabilidade; mudança da rede metabólica ou de qualquer mapa de limites além da coluna cinética
declarada; tornar E emergente (exigiria a via de síntese de serina regulada, não só transporte);
Km humano ou específico de serina (não existe medida publicada que eu tenha encontrado);
decidir a questão traçador-versus-arteriovenoso da ureia; recalibração de ATPM ou VO₂;
perfusão reduzida; ciclo da glutamina zonado; tumor como agente com rede própria;
qualquer alegação de calibração ou validação do modelo a partir da execução numérica;
commit ou push no Git; promoção de estágio formal.

---

## ADENDO A — o denominador de KT4 é uma densidade celular que o artigo não publica

Escrito em 2026-12-08, **com os seis braços ainda rodando e nenhum resultado lido**. Nenhuma
previsão KT0–KT9 muda; o que muda é como KT4 deve ser lida e relatada.

Fui rastrear de onde vem a faixa "medida" de 0,003–0,016 unidades/célula que uso como denominador.
Ela está em `notebooks/literature_ganguly_2026_12_07/MAPEAMENTO_ARTIGO_MODELO_PT.md` e **não é uma
medida direta**: o artigo de Ganguly reporta serina acumulada no meio em 24 h (Fig. 2l: 4,65 µM
no CM de sgPhgdh contra 1,95 µM no controle) e **não informa a densidade de células nem o volume
de meio**. A conversão para unidades do modelo foi feita supondo densidades de 1–5 × 10⁵/mL:

| densidade suposta | taxa em unidades/célula |
|---|---|
| 1 × 10⁵ /mL | 0,016 |
| 2,5 × 10⁵ /mL | 0,0065 |
| 5 × 10⁵ /mL | 0,0032 |

A taxa é **inversamente proporcional** à densidade suposta. Logo "10× o medido" não é uma distância
a uma medida: é uma distância a uma **suposição minha**.

### A reformulação, que é mais forte e não mais fraca

Invertendo a conta, a capacidade de cruzamento do pré-voo corresponde a uma densidade de ensaio de:

| P | E de cruzamento | densidade implicada |
|---|---|---|
| baixo (extração 18,0%) | 0,1612 | 9 926 células/mL |
| central (24,5%) | 0,1709 | 9 362 células/mL |
| alto (30,9%) | 0,1818 | 8 801 células/mL |

**O mecanismo só fecha se o ensaio da Fig. 2l tiver sido feito a ≈ 10⁴ hepatócitos/mL** — cerca de
dez vezes mais esparso que o limite inferior da faixa plausível de cultura primária. A dez vezes
essa densidade, a capacidade medida fica dez vezes curta.

Isso converte o resultado numa **pergunta mensurável dirigida aos autores**: qual era a densidade
de plaqueamento e o volume de meio da Fig. 2l? Um único número publicado decide entre as duas
leituras. É esse tipo de afirmação — não "o modelo roda" — que sustenta uma submissão.

**Como relatar:** KT4 continua pontuada como registrada (cruza ou não cruza K). Mas a frase
"10× a capacidade medida" **não pode** aparecer sozinha na tese. Tem de vir sempre com a densidade
suposta ao lado, e com a tabela acima.
