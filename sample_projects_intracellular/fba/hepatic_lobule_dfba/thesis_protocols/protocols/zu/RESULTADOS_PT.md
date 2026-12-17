# Protocolo ZU — a fronteira de ureia é da uniformidade, não do lóbulo (2026-12-08)

7 braços, 400 passos (8 min), **todos rc=0**, serina plasmática zero. Previsões ZU0–ZU9 registradas
em `PROTOCOL_ZU.md` antes de rodar (decisão `postabsorptive-human-urea-zonation-2026-12-08`, gate
aprovado; adendo A documenta a falha de serialização da tentativa 1). Binário idêntico ao dos
protocolos SZ, DS, IL, NU e NH. Nenhum arquivo protegido mudou. Ureia total do lóbulo **idêntica
(1350 unidades)** nos seis braços de média 0,45, verificada por asserção.

## O resultado: ZU5 passou

**`ASS1_060` completou os 400 passos, onde o braço uniforme de ureia 0,60 foi rejeitado no passo 349
do protocolo NH.** Mesma ureia total, mesma geometria, mesmo binário. A única diferença é a
distribuição: o perfil ASS1 tira ureia do pericentral (peso 0,67 no segmento 7) e põe no periportal.

**Portanto a conclusão do protocolo NH — "a ureia sustentável vai de 0,45 a 0,60 com exportação" —
vale apenas para tarefa uniforme.** É uma propriedade da suposição, não do lóbulo. O NH precisa ser
lido com essa ressalva.

O mecanismo é coerente com o protocolo VO: as rejeições eram travadas por {oxigênio, amônia} nos
voxels pericentrais, no fim do caminho do sangue. Mover a carga de ureia para o periportal, onde o
sangue chega primeiro, alivia exatamente o ponto que quebrava.

## Placar

| | Previsão | Resultado |
|---|---|---|
| ZU0 | balanço ≤ 1e-9 pmol, sem reparo | **passou** — 6,3 a 8,9 ×10⁻¹⁴ |
| ZU1 | CPS1_on a ≤ 5% do controle | **inavaliável** (ver abaixo) |
| ZU2 | **NAGS_on é rejeitado** | **falhou** — completou, rc=0 |
| ZU3 | ASS1_on supera o controle em serina | **inavaliável** (ver abaixo) |
| ZU4 | UNIg_on completa (controle de g) | **passou** |
| ZU5 | **ASS1_060 completa onde o uniforme 0,60 caiu** | **passou** |
| ZU6 | lactato por serina = 1,0 ± 0,15, referência casada | **passou** — **1,0000** |
| ZU7 | ordem ASS1 > CPS1 ≈ uniforme > NAGS | **inavaliável** (erro de desenho meu) |
| ZU8 | rejeições travadas por {oxigênio, amônia} | **vazio** — não houve rejeição |
| ZU9 | protegidos intactos | **passou** |

4 passaram, 1 falhou, 3 inavaliáveis por erro meu, 1 sem evento.

## O erro de desenho, e o que ele ensina

Todos os braços aceitos dão **exatamente 12,754 µM e 49,9% de captação**, até a terceira casa, com
perfis que carregam o anel com 49% mais ureia (NAGS) ou 14% menos (ASS1).

Não é coincidência: a tarefa de serina está **fixada** (limite inferior = superior = 0,141) nos 788
hepatócitos do anel. Enquanto o LP for viável, a exportação é exatamente 788 × 0,141 = 111,11
unidades, e a serina de tecido é determinada pela tarefa e pela cinética do tumor, não pela ureia.

Isto já estava registrado no projeto — **o fluxo de serina do hepatócito é imposto, não emergente** —
e eu não apliquei ao desenhar o protocolo. As previsões ZU1, ZU3 e ZU7 pediam ao modelo uma variação
que a configuração não permite. **Não falharam por biologia, falharam por desenho.**

**Consequência para a tese, e precisa estar escrita no texto:** com a tarefa fixada, o modelo
responde se o fígado **consegue sustentar** uma exportação imposta, não **quanto escolheria**
exportar. Qualquer pergunta sobre magnitude de exportação exige transporte cinético no lugar da
tarefa fixada.

## O que o protocolo mediu de fato

**ZU6, o custo marginal, finalmente fechou.** Com `UNI_off` casado ao `U045_on` do NH (mesmo g 2,413,
mesma ureia 0,45, só a exportação difere): **lactato por serina = 1,0000**, O₂ por serina = 0,611.
Esta lacuna ficou inavaliável nos protocolos NU (NU6) e NH (NH7) por falta de referência casada.

**Separação de perfil e g (ZU4).** NAGS_on contra UNIg_on, com g casado em 4,504: lactato idêntico
(−2698,6 nos dois), O₂ diferindo 0,04% (−18758,3 contra −18749,9). **Redistribuir a ureia a ureia
total constante quase não muda o metabolismo do lóbulo**, desde que o LP permaneça viável.

A diferença aparece sem exportação e com g diferente: NAGS_off lactato −2587,5 contra UNI_off
−3494,8. Mas aí g difere (4,504 contra 2,413), então **o efeito está confundido e não é atribuível
ao perfil**.

## Para a tese

1. **A fronteira de ureia é da uniformidade.** Resultado principal, e corrige o NH.
2. **Hipótese gerada pelo modelo, não resultado:** se todas as enzimas do ciclo fossem pericentrais,
   o fígado faria o trabalho caro onde o recurso é escasso. O ASS1 ser periportal — a exceção que
   Yakubovsky et al. destacam como conservada com camundongo — pode ser o que torna o arranjo viável.
   **Não testei isso; é uma conjectura que o modelo sugere.**
3. **A zonação da ureia não restringe o abastecimento do tumor pericentral** nas condições testadas,
   contra a previsão ZU2. O NAGS_on completou carregando o anel com 49% mais ureia.

## Limites

- Os perfis são de **mRNA** (Yakubovsky et al., Nature 653:1149, 2026); o artigo valida proteína só
  para PCK2 e GLUT2. **mRNA zonado não implica fluxo zonado.**
- Digitalização da Fig. 3b por leitura de pixels, com verificação visual da sobreposição; sem acesso
  aos valores numéricos dos autores.
- O fator g não pode ser zonado sem mexer no motor; cada braço usa o g mínimo do seu hepatócito de
  maior ureia, e só o par NAGS_on/UNIg_on é casado em g.
- Um ponto por perfil, sem repetição; 400 passos.
- A fronteira não foi localizada com o perfil ASS1: só sei que 0,60 passa.
- **Nada aqui é calibração nem validação.**
