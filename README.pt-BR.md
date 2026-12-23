# Hipótese acerca da natureza da propagação de onda eletromagnética no espaço-tempo

**Departamento de Pesquisa e Desenvolvimento, Tagnect L.L.C.** (Wyoming, EUA)
**Autor:** Ieso Dutra Junior · [Read in English](README.md)

Este repositório reúne o manuscrito (original em inglês e tradução para o
português) e dois conjuntos independentes de verificações, para que qualquer
interessado possa reproduzir e testar as afirmações do trabalho:

| Pasta | Conteúdo | Ferramenta |
|---|---|---|
| `manuscript/` | O manuscrito em inglês (`en/`) e em português do Brasil (`pt-BR/`), em PDF (para leitura) e Word (fonte editável) | Leitor de PDF / Word |
| `lean/` | Provas verificadas por máquina das identidades algébricas e analíticas em que o argumento se apoia | Lean 4 + Mathlib |
| `matlab/` | Verificações numéricas e simulações de cada etapa que exige cálculo, cada uma comparada ao número impresso no manuscrito | MATLAB ou GNU Octave |
| `python/` | O programa original das folhas de carga da Seção 2.12 (Tabela 5.18) | Python 3 + NumPy |
| `data/` | Dados de entrada: os 96 pontos de Drexhage (Tabela 5.21), uma história de ionização do CAMB (Tabela 5.1), o fator de forma da largura finita e os espectros de pares de léptons do CMS e do ATLAS (Seção 2.17; fontes em `data/SOURCES.md`) | CSV |
| `tools/` | Scripts que regeneram `data/camb_opacity.csv` (com o CAMB) e `data/cosmic_opacity_P4.csv` (profundidades ópticas da Seção 2.18) | Python |

## A hipótese em um parágrafo

A propagação eletromagnética é tratada como interação direta entre cargas ao
longo do cone nulo (Fokker, Wheeler–Feynman), sem graus de liberdade
independentes de campo. O próprio cone vem da eletrodinâmica pré-métrica (lei
constitutiva local e linear), e uma condição de contorno no futuro (P4: nenhum
campo livre de radiação no infinito nulo futuro) fixa a seta da radiação. O
manuscrito deriva as consequências (reação de radiação, lei de Larmor,
transversalidade, Purcell/Drexhage, refração temporal, caudas em Schwarzschild,
gravitação da energia em trânsito) e diz quais estão provadas, quais foram
testadas numericamente e quais permanecem em aberto.

## Como rodar

### Lean (provas)

```bash
# instale o elan uma vez: https://lean-lang.org/install/
cd lean
lake exe cache get     # baixa o Mathlib pré-compilado (cerca de 5 GB em disco)
lake build             # verifica todas as provas
```

`lake build` deve terminar com `Build completed successfully`. Nenhuma prova usa
`sorry`; `#print axioms` em cada teorema lista apenas os três axiomas padrão do
Lean (`propext`, `Classical.choice`, `Quot.sound`).

### MATLAB / Octave (numérico)

```matlab
cd matlab
run_all                          % todas as verificações, cerca de 1 minuto
run_all_quick = true; run_all    % pula os dois scripts mais lentos (s10, s15)
```

Num terminal com Octave: `cd matlab && octave --no-gui --eval run_all`.

Cada verificação imprime uma linha:

```
[PASS] <o que é verificado>   computed <valor> | manuscript <valor> | tol <tolerância>
```

e a execução termina com a contagem de verificações aprovadas e reprovadas. O
registro completo vai para `matlab/results.txt`.

### Python (programa original das folhas)

```bash
pip install numpy
python3 python/charge_sheets.py
```

## Situação das verificações

Verificado antes da publicação (versão 1.0.6) no GNU Octave 8.4.0 e, para os arquivos Lean, inalterados desde a versão 1.0.4, no Lean 4.37.0 / Mathlib v4.37.0:

* **Lean:** 56 teoremas em 9 arquivos, todos compilados, sem `sorry`.
* **MATLAB/Octave:** 280 verificações em 20 scripts, 280 aprovadas, 0 reprovadas
  (cerca de 2 minutos em dois núcleos). O registro dessa execução está em
  `matlab/results.txt`. Os pseudoexperimentos opcionais do s19
  (`s19_ntoys = 4000; s19_lhc_dilepton_cms`, cerca de 30 minutos) não fazem parte do `run_all`.

O código MATLAB usa apenas o MATLAB básico (sem toolboxes): `integral`, `fzero`,
`fminbnd`, `fminsearch`, `ode45`, `interp1`, `polyfit`. Foi escrito para rodar
sem alterações no MATLAB R2016b ou posterior; aqui foi executado no GNU Octave,
não no MATLAB.

## O que está provado em Lean

| Arquivo | Manuscrito | Enunciados |
|---|---|---|
| `Absorber.lean` | §2.3, §2.15, Tabela 5.14 | Identidade do absorvedor de Wheeler–Feynman (leituras retardada e avançada); soma de pares `Σ_{a≠b} q_a q_b = Q² − Σ q²`; razão `1 − 1/N` para cargas iguais |
| `Transversality.lean` | §2.6 | Teorema da transversalidade no cone; o termo extra fora do cone; limite estático (Coulomb); padrão de dipolo `|n×p|² = |p|² − (n·p)²` |
| `Coverage.lean` | §2.7, Tabela 5.16 | Peso de Narlikar `w = (f−p)/(2−f−p)`: invariância sob cobertura estática, casos particulares, os limites 0, 1/3, 3/5 de uma cobertura opaca, a leitura rejeitada 2/3; integrais de calota `(4−3u−u³)/8`, `(2−3u+u³)/4`; tensor planar |
| `Premetric.lean` | §2.9–2.11 | Determinante de Fresnel da matriz de onda no vácuo e em meios isotrópico, uniaxial (fatora em duas folhas) e biaxial; invariância de `(ω²−k²)²` sob boost; ausência de cone real em assinatura euclidiana |
| `TimeRefraction.lean` | §2.12 | Identidade das duas populações (movimento comum + energia interna não negativa); amplitudes da troca súbita; cota de energia por MA–MG; cota do wronskiano |
| `Radiation.lean` | §2.5, §2.8, §2.11, §2.15 | `∫₀^π sin³ = 4/3` (Larmor); médias no período; identidade do fluxo das duas cascas; `2(1−cos θ) = 4 sen²(θ/2)` e a forma estável da separação; limiar de Cherenkov `nβ ≥ 1` |
| `DirectAction/Kernel.lean` | §2.16 | Separação da interação de Fokker em partes de Coulomb e transversal no espaço de Fourier; projeção transversal; potência na zona próxima `1 + (kr)²`, amplitude dentro de `(kr)²/2`, atraso de fase |
| `DirectAction/FiniteWidth.lean` | §2.17 | Primeiro momento nulo de um perfil simétrico; momentos da caixa e da caixa de um só lado; tempo mínimo de transferência `√max(0, L² − ε)`. As transformadas de Fourier e o limite que elimina o termo em Q² não estão formalizados |
| `DirectAction/Opacity.lean` | §2.18 | Peso `w = tanh[(τ_f − τ_p)/2]`; `w < 1` para profundidades finitas; sinal de `w`; escape `e^{−τ}` estritamente decrescente |

O Lean verifica a álgebra e a análise dessas etapas; não verifica se os
postulados físicos são verdadeiros. Cada enunciado é a identidade exata usada no
texto, com suas hipóteses explícitas.

## O que é simulado em MATLAB

| Script | Manuscrito | Conteúdo |
|---|---|---|
| `s01_fokker_basics` | §2.2–2.6 | Coulomb a partir da ação de Fokker, termo de Schott, transversalidade |
| `s02_coverage_weight` | §2.7, Tabela 5.16 | Cobertura incompleta, peso de Narlikar, valor no ΛCDM |
| `s03_mirrors` | §2.7, Tabelas 5.2–5.4 | Espelho perfeito, prata sem e com perdas (Chance–Prock–Silbey), tensor de cobertura |
| `s04_drexhage_fit` | §2.7, §2.17, Tabelas 5.17, 5.21 | Ajuste do modelo de duas interfaces aos 96 pontos de Drexhage; erros de Newey–West da fração perpendicular; amortecimento empírico da onda refletida (não é massa do fóton) |
| `s05_optical_depths` | §2.8, Tabela 5.1 | Profundidade óptica de Thomson ao longo de raios nulos, futuro e passado (história do CAMB) |
| `s06_free_field_and_sources` | §2.8, Tabela 5.6 | Campo livre `R = (F_ret − F_adv)/2`, condições de P4 sobre as fontes |
| `s07_premetric_lorentz` | §2.9–2.10, Tabelas 5.5, 5.7–5.9 | Quártica de Fresnel, núcleo, invariância de Lorentz, Fizeau |
| `s08_cherenkov_matter_cone` | §2.11, Tabela 5.10 | Limiar de Cherenkov num vácuo uniaxial |
| `s09_light_deflection` | §2.12, Tabela 5.11 | Traçado de raios em `n(r) = 1 + (1+γ)GM/(c²r)` |
| `s10_regge_wheeler_tails` | §2.13, Tabela 5.12 | Caudas em lei de potência em Schwarzschild; nenhuma no espaço plano |
| `s11_axion_skewon` | §2.14, Tabela 5.13 | Partes principal, áxion e skewon da lei constitutiva |
| `s12_linet_cross_force` | §2.15, Tabela 5.15 | Força cruzada num haltere de duas cargas, núcleo estático de Copson–Linet |
| `s13_gravity_estimates` | §2.15, Tabela 5.14 | Ordens de grandeza da gravitação da energia em trânsito |
| `s14_time_refraction` | §2.12, Tabela 5.18 | Refração temporal no contínuo: modo único, cota do wronskiano, pacotes, duas populações |
| `s15_charge_sheets` | §2.12, Tabela 5.18 | Refração temporal por ação direta: somas retardadas sobre folhas de carga, convergência no passo, extrapolação |
| `s16_kernel_split_near_zone` | §2.16 | Partes instantânea (de Coulomb) e transversal do núcleo de Fokker; fase e amplitude na zona próxima |
| `s17_finite_width_cone` | §2.17 | Cone de largura finita: potencial estático, momentos dos perfis, fatores de forma do tipo tempo e do tipo espaço, continuação analítica do fator da caixa, contraexemplo de Cauchy, tempo mínimo de transferência |
| `s18_opacity_weight` | §2.18 | Peso do absorvedor material a partir das profundidades ópticas do futuro e do passado: identidades e os valores da §2.18 recalculados das profundidades tabeladas em 261 frequências (`data/cosmic_opacity_P4.csv`, gerado por `tools/make_cosmic_opacity.py`), e as bordas das faixas localizadas por busca de raiz (`data/cosmic_opacity_P4_edges.csv`) |
| `s19_lhc_dilepton_cms` | §2.17 | Ajuste por verossimilhança perfilada aos espectros de pares de léptons do CMS a 13 TeV, variações, pseudoexperimentos opcionais (no ponto da malha 1,2271 × 10⁻⁴ fm) |
| `s20_lhc_dilepton_atlas` | §2.17 | Espectros do ATLAS diante do fundo simulado, reduções previstas, combinação com o CMS |

As funções comuns ficam em `matlab/common/` (uma função por arquivo, para que o
código rode tanto no MATLAB quanto no Octave).

## Observações para reprodução

* **CAMB.** `data/camb_opacity.csv` foi gerado com o CAMB 1.5.9 (RECFAST) por
  `tools/make_camb_opacity.py`. Com ele, a profundidade óptica passada até
  z = 1500 é 22,73; outras versões do CAMB ou outros códigos de recombinação
  podem diferir no terceiro algarismo significativo.
* **Profundidades ópticas da Seção 2.18 (s18).** `python tools/make_cosmic_opacity.py`
  (numpy, scipy, pandas; cerca de dois minutos) regenera `data/cosmic_opacity_P4.csv` a partir
  de `data/camb_opacity.csv` e de constantes publicadas, e localiza por busca de raiz as bordas
  das faixas citadas na Seção 2.18 (`data/cosmic_opacity_P4_edges.csv`); o workflow
  `opacity.yml` confere que ele reproduz os dois arquivos a 1e-6. Foi escrito para a v1.0.5, independentemente do
  programa que produziu a tabela da v1.0.4, que não foi arquivado;
  `data/cosmic_opacity_P4_comparison_v104.csv` dá a razão entre as duas tabelas em cada
  coluna e a causa de cada diferença.
* **Caudas de Regge–Wheeler (s10).** O expoente ajustado depende da origem do
  tempo. Medido a partir da chegada do pulso direto, o ajuste dá −5,05 e −7,00
  para l = 1 e 2 (os −5 e −7 de Price); medido a partir de t = 0 em
  600 ≤ t ≤ 1600, dá −5,43 e −7,53. O script imprime os dois.
* **Folhas de carga (s15).** A versão MATLAB reproduz o programa Python à
  precisão de máquina numa malha pequena (soma retardada dupla literal contra a
  recursão O(N)).
* **PDF.** Os PDFs foram exportados dos arquivos Word pelo Microsoft Word. Para
  gerar um novo após editar, use o Word (Arquivo → Salvar como → PDF); outros
  conversores podem descartar as equações.
* Na tradução, os rótulos internos das figuras permanecem em inglês.

## Como citar

Cite o preprint arquivado no Zenodo. O DOI sempre aponta para a versão mais recente:

> Dutra Junior, I. (2026). *Hypothesis on the nature of electromagnetic wave
> propagation in spacetime* [Preprint]. Research and Development Department,
> Tagnect L.L.C. Zenodo. https://doi.org/10.5281/zenodo.25342492

BibTeX:

```bibtex
@techreport{DutraJunior2026,
  author      = {Dutra Junior, Ieso},
  title       = {Hypothesis on the nature of electromagnetic wave propagation in spacetime},
  institution = {Research and Development Department, Tagnect L.L.C.},
  type        = {Preprint},
  year        = {2026},
  doi         = {10.5281/zenodo.25342492},
  url         = {https://doi.org/10.5281/zenodo.25342492}
}
```

## Licença

Copyright © 2026 Tagnect L.L.C., Departamento de Pesquisa e Desenvolvimento.

* **Código** (`lean/`, `matlab/`, `python/`, `tools/`): licença MIT (`LICENSE`).
  Qualquer pessoa pode usar, modificar e redistribuir, mantendo o aviso de
  direito autoral.
* **Manuscrito e arquivos de dados** (`manuscript/`, `data/`): Creative Commons
  Atribuição 4.0 Internacional (`LICENSE-CC-BY-4.0.md`). Qualquer pessoa pode
  compartilhar e adaptar, inclusive comercialmente, desde que credite o autor.
* Os dados de Drexhage foram digitalizados de Chance, Miller, Prock e Silbey
  (1975), doi:10.1063/1.431483; cite essa fonte ao usá-los.
