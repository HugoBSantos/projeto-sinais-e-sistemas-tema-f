# Análise espectral da temperatura do ar em Belém (INMET A201)

Projeto 2 de Sinais e Sistemas (Tema F): mede os ciclos diário e de meio dia na temperatura horária de Belém com a FFT e projeta um passa-baixas que retira o ciclo diário.

## Sumário

- [Contexto do projeto e dataset](#contexto-do-projeto-e-dataset)
- [Stack tecnológica](#stack-tecnológica)
- [Arquitetura](#arquitetura)
- [Modelo de dados](#modelo-de-dados)
- [Estrutura de pastas](#estrutura-de-pastas)
- [Como rodar](#como-rodar)
- [Resultados](#resultados)
- [Licença](#licença)
- [Autores](#autores)

## Contexto do projeto e dataset

Trabalho da disciplina Sinais e Sistemas (2026.2, Prof. Fábio Araújo, turma EC6MA). O enunciado e o material de apoio estão em [`docs/`](docs/).

A pergunta do tema é: que ciclos aparecem na temperatura do ar (diário = 1 ciclo/dia, meio dia = 2 ciclos/dia) e qual a amplitude de cada um, em °C?

Os dados são estes:

| Item | Valor |
|---|---|
| Fonte | INMET, dados históricos anuais ([portal.inmet.gov.br/dadoshistoricos](https://portal.inmet.gov.br/dadoshistoricos)) |
| Estação | A201, Belém-PA (automática) |
| Variável analisada | temperatura do ar, bulbo seco (°C) |
| Amostragem | 1 valor por hora, horário em UTC no arquivo original |
| Período usado | 01/01/2025 a 29/11/2025 (333 dias, horário local) |

O período termina em 29/11 porque a estação não registrou nada de 30/11 à 1h (horário de Belém) até o fim do ano: são 764 horas seguidas sem dado, dezembro inteiro. Interpolada, essa falha vira uma reta sem ciclo diário e reduz as amplitudes em cerca de 8,5 %. O zip de 2025 que o portal do INMET publica hoje traz o mesmo CSV, sem dezembro (conferido em 10/12/2026).

As frequências estão em ciclos/dia, com `fs = 24` amostras/dia (1 c/d ≈ 11,57 µHz).

## Stack tecnológica

- Python 3.13 em notebook Jupyter
- NumPy e SciPy (FFT, janelas, `decimate`, projeto de filtros IIR e FIR)
- pandas e PyArrow (tratamento e Parquet)
- Matplotlib (figuras)
- requests (download do arquivo do INMET)

## Arquitetura

O notebook começa com um pipeline em três camadas (seção 0). Depois vêm as etapas 4.1 a 4.9 do enunciado, que leem só a camada gold.

```mermaid
flowchart LR
    A[Portal INMET<br/>zip anual] --> B[Bronze<br/>CSV original da A201]
    B --> C[Silver<br/>todas as variáveis<br/>grade horária, hora local]
    C --> D[Gold<br/>temperatura do PERIODO<br/>interpolada]
    D --> E[Etapas 4.1 a 4.9<br/>espectro, aliasing, filtros]
    E --> F[figuras/*.png]
```

Só o bronze é cache. O silver e o gold são refeitos a cada execução, então qualquer parâmetro alterado chega até o fim.

### Bronze (`dados/bronze/`)

Guarda o CSV do INMET sem nenhuma alteração. O notebook primeiro procura em `dados/` um CSV com a estação (`ESTACAO`) e o ano (`ANO`) no nome. Se não achar, baixa o zip anual do portal (cerca de 90 MB, todas as estações), mantém o zip só na memória e grava apenas o CSV da A201.

### Silver (`dados/silver/`)

Lê os dois formatos do INMET: o arquivo anual e o do BDMEP. As regras são:

- números com vírgula decimal convertidos para `float`; `-9999`, `null` e vazio viram `NaN`;
- horários repetidos ficam com a primeira ocorrência;
- a grade horária é refeita (hora que falta no arquivo vira linha com `NaN`);
- conversão de UTC para `America/Belem` (UTC−3). Isso muda só a fase do espectro, não a amplitude;
- a temperatura de bulbo seco é renomeada para `temp_c`, e valores fora de 15 a 42 °C viram `NaN`.

### Gold (`dados/gold/`)

Fica só com a temperatura e só com o `PERIODO`, com estas regras:

- mantém só dias locais completos (múltiplos de 24 h). Com número inteiro de dias, 1 e 2 c/d caem em pontos exatos da FFT;
- as falhas são preenchidas por interpolação linear no tempo, porque a FFT exige amostras igualmente espaçadas. A coluna `interpolado` marca essas horas;
- o notebook informa quantas horas foram preenchidas e o tamanho do maior buraco. Avisa se o buraco passar de 1 dia ou se o período tiver menos de 60 dias (o mínimo do enunciado).

A interpolação fica no gold porque é uma decisão da análise. O silver guarda os dados como o INMET publicou.

### Etapas da análise

| Seção | O que faz |
|---|---|
| 4.1 | Valida a FFT: SFTD pela soma × FFT ($N_0 = 8$) e soma de senoides de 50 e 120 Hz |
| 4.2 | Descreve o sinal: fs, N, T, Nyquist e Δf |
| 4.3 | Espectro de amplitude (média removida) e tabela de picos |
| 4.4 | Vazamento com e sem janela (trecho de 30,5 dias) e perda de resolução em registros curtos |
| 4.5 | Compara março (chuvoso) e outubro (menos chuvoso), no lugar do espectrograma |
| 4.6 | Aliasing: `x[::7]` sem filtro e depois com `decimate` |
| 4.7 | Requisitos e projeto do passa-baixas: Butterworth (IIR) e Kaiser (FIR) |
| 4.8 | Sinal antes e depois do filtro (`sosfiltfilt` e `sosfilt` causal) |
| 4.9 | Resposta à pergunta, com incerteza ±Δf/2 |

## Modelo de dados

### Gold: `dados/gold/temperatura_A201_gold.parquet`

Uma linha por hora, 7.992 linhas.

| Coluna | Tipo | Descrição | Camada de origem |
|---|---|---|---|
| `instante_local` (índice) | `datetime64[us, America/Belem]` | início da hora, horário de Belém | silver |
| `temp_c` | `float64` | temperatura do ar (°C), sem falhas | silver (`temp_c`), interpolada no gold |
| `interpolado` | `bool` | `True` se a hora foi preenchida por interpolação | gold |

### Silver: `dados/silver/inmet_A201_horario.parquet`

Uma linha por hora do arquivo inteiro, 8.760 linhas, 17 colunas `float64`.

| Coluna | Tipo | Descrição | Camada de origem |
|---|---|---|---|
| `instante_local` (índice) | `datetime64[us, America/Belem]` | início da hora, horário de Belém | bronze (data + hora UTC) |
| `temp_c` | `float64` | temperatura de bulbo seco (°C); `NaN` se faltou ou ficou fora de 15 a 42 °C | bronze |
| demais 16 colunas | `float64` | precipitação, pressão, radiação, ponto de orvalho, umidade e vento, com os nomes originais do INMET | bronze |

## Estrutura de pastas

```
.
├── projeto2_tema_f.ipynb      # notebook: pipeline (seção 0) + etapas 4.1 a 4.9
├── requirements.txt
├── dados/
│   ├── bronze/                # CSV original do INMET (A201, 2025)
│   ├── silver/                # Parquet com todas as variáveis
│   └── gold/                  # Parquet com a temperatura pronta para a FFT
├── figuras/                   # PNGs gerados pelo notebook (4.1b a 4.8)
└── docs/                      # enunciado e material de apoio (PDF e .md)
```

## Como rodar

```bash
git clone https://github.com/HugoBSantos/projeto-sinais-e-sistemas-tema-f.git
cd projeto-sinais-e-sistemas-tema-f
python -m venv .venv
source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Abra `projeto2_tema_f.ipynb` no VS Code ou no Jupyter, selecione o kernel do `.venv` e use Run All. O CSV de 2025 já vem em `dados/bronze/`, então não é preciso internet.

A única variável de ambiente é opcional:

| Nome | Tipo | Descrição |
|---|---|---|
| `PASTA_DADOS` | caminho | pasta raiz das camadas bronze/silver/gold. Padrão: `dados` |

Os parâmetros que o professor pode pedir para mudar na apresentação ficam na primeira célula de código. Depois de alterar, rode tudo de novo.

| Parâmetro | Padrão | Efeito |
|---|---|---|
| `ANO`, `PERIODO` | 2025, 01/01 a 29/11 | trecho analisado. Outro ano baixa o zip do INMET |
| `DIAS_VAZAMENTO` | 30,5 | duração do trecho da 4.4a |
| `JANELA` | `"hann"` | janela da 4.4 (`"hamming"`, `"blackman"`...) |
| `DIAS_RESOLUCAO` | 60, 7, 1,5 | durações comparadas na 4.4b |
| `PERIODO_A`, `PERIODO_B` | março e outubro, 30 dias | trechos da 4.5 |
| `M`, `DIAS_ALIASING` | 7, 56 | fator de subamostragem e duração da 4.6 |
| `F_PASS`, `F_STOP` | 0,3 e 0,8 c/d | bordas da passagem e da rejeição |
| `RIPPLE_DB`, `ATEN_DB` | 1 dB, 30 dB | requisitos do filtro |

## Resultados

Valores com os parâmetros padrão (2025, 333 dias). Dentro do período só 1 hora foi interpolada (0,01 %).

### Ciclos encontrados (4.3 e 4.9)

Com Δf = 0,0030 c/d:

| Ciclo | Frequência (c/d) | Período | Amplitude (°C) |
|---|---|---|---|
| diário | 1,0000 ± 0,0015 | 24 h | 3,392 |
| meio dia | 2,0000 ± 0,0015 | 12 h | 1,227 |
| 3º harmônico | 3,0 | 8 h | 0,278 |
| 4º harmônico | 4,0 | 6 h | 0,249 |

![Espectro de amplitude](figuras/4.3_espectro.png)

A metade da amplitude térmica diária, (Tmáx − Tmín)/2, dá em média 4,22 °C, acima dos 3,392 °C do ciclo diário. A diferença existe porque a curva de um dia não é uma senoide pura, e parte da variação aparece nos harmônicos.

### Dois períodos (4.5)

Em 1 c/d, a amplitude foi de 2,56 °C em março e 3,97 °C em outubro. Em 2 c/d, foi de 1,16 °C e 1,30 °C.

### Aliasing (4.6)

Com `x[::7]` (fs' ≈ 3,43 c/d), aparece um pico falso de 1,11 °C em 1,43 c/d, que é o alias de 2 c/d. Com `decimate`, esse pico cai para 0,12 °C.

### Filtro (4.7 e 4.8)

| Versão | Ordem | Coeficientes | Atraso | Passagem (pior) | Rejeição (pior) |
|---|---|---|---|---|---|
| IIR Butterworth | 5 | 12 | 36 a 43 h (varia com f) | −0,97 dB | 36,9 dB |
| FIR Kaiser | 74 | 75 | 37 h (constante) | −0,21 dB | 30,6 dB |

As duas versões atendem aos requisitos. Com o Butterworth aplicado por `sosfiltfilt`, o ciclo diário cai de 3,392 °C para 0,002 °C (−63,3 dB), sem atraso. A versão causal (`sosfilt`) atrasa o sinal em 40 h.

## Licença

[MIT](LICENSE). Os dados meteorológicos são do INMET e foram obtidos no portal público da instituição.

## Autores

- Hugo Brasil dos Santos
- Gabriel Eli de Almeida Dias
- João Felipe Pacheco Ferreira
