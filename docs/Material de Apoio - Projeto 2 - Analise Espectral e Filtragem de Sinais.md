# Análise espectral e filtragem de sinais

Sinais e Sistemas · Material de apoio ao projeto

*DFT, FFT, janelas, espectrograma e filtros digitais em Python*

Professor: Fábio Rocha de Araújo

> Conversão dos slides originais (32 páginas). Os números entre colchetes são os dos slides. Os gráficos foram substituídos por descrições em blocos "Figura".

> **Figura (capa):** sinal no tempo (0 a 0,05 s) e seu espectro, com raias de 2 em 0 Hz, 3 em 50 Hz e 1,5 em 120 Hz.

## [02] Roteiro: do sinal gravado ao sinal filtrado

| Parte | Tema | Conteúdo |
|---|---|---|
| 01 | Do sinal ao espectro | DFT, relação com a SFTD, FFT, eixo em hertz e amplitudes |
| 02 | Parâmetros da medida | Nyquist, resolução, vazamento, janela e aliasing |
| 03 | Espectrograma | Frequência ao longo do tempo e escolha do trecho |
| 04 | Filtros digitais | Requisitos, decibel, FIR e IIR, polos e atraso |
| 05 | Em Python | Código de cada etapa, exemplo completo e erros comuns |

---

## 01 · Do sinal ao espectro

### [03] Introdução

O espectro mostra quais frequências formam um sinal e com que amplitude cada uma aparece. Com o sinal amostrado, o espectro é calculado pela DFT.

**Transformada Discreta de Fourier**

$$X[k] = \sum_{n=0}^{N-1} x[n]\, e^{-j2\pi kn/N}$$

N amostras no tempo geram N valores na frequência.

### [04] O que o espectro mostra

Exemplo: nota Lá de um violão (110 Hz). A forma de onda se repete a cada 1/110 s, mas não é uma senoide. O espectro mostra que ela é a soma de senoides em 110 Hz e nos múltiplos de 110 Hz.

> **Figura:** no tempo, onda periódica não senoidal entre cerca de −1,5 e 1,5. Na frequência, raias de amplitude 1 (110 Hz), 0,5 (220 Hz), 0,35 (330 Hz), 0,2 (440 Hz) e 0,1 (550 Hz).

### [05] A DFT de um período é a SFTD

Para uma sequência periódica de período $N_0$, calculada sobre exatamente um período:

$$c_k = \frac{X[k]}{N_0}$$

Exemplo: $x[n] = 1 + 2\cos(\pi n/4) + \operatorname{sen}(\pi n/2)$, $N_0 = 8$.

| n | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| x[n] | 3 | 3,414 | 1 | −1,414 | −1 | 0,586 | 1 | 1,414 |

| k | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| \|c_k\| | 1 | 1 | 0,5 | 0 | 0 | 0 | 0,5 | 1 |

> Para um sinal que não é periódico, a DFT trata o trecho gravado como um período de uma sequência que se repete.

### [06] A DFT, símbolo por símbolo

A DFT compara o sinal com N senoides complexas de frequências diferentes. Cada X[k] mede o quanto o sinal se parece com a senoide de índice k.

$$X[k] = \sum_{n=0}^{N-1} x[n]\, e^{-j2\pi kn/N}, \qquad k = 0, 1, \ldots, N-1$$

| Símbolo | Significado |
|---|---|
| $x[n]$ | Amostra n do sinal, tomada no instante $n/f_s$. |
| $N$ | Número de amostras do trecho analisado. |
| $k$ | Índice da frequência; vai de 0 a N − 1. |
| $e^{-j2\pi kn/N}$ | Senoide complexa que completa k ciclos dentro das N amostras. |
| $X[k]$ | Número complexo: o módulo dá a amplitude e o ângulo dá a fase da componente k. |
| $f_s$ | Taxa de amostragem, em amostras por segundo (Hz). |

### [07] FFT: o mesmo resultado com menos contas

A soma direta da DFT exige cerca de $N^2$ multiplicações. A FFT (Fast Fourier Transform) divide o cálculo em DFTs menores e reaproveita resultados, com cerca de $N \log_2 N$ operações.

| N | Soma direta ($N^2$) | FFT ($N \log_2 N$) |
|---|---|---|
| 1 024 | 1 048 576 | 10 240 |
| 65 536 | 4,3 bilhões | 1 048 576 |
| 1 048 576 | 1,1 trilhão | 21 milhões |

**Origem**

- **1805 · Gauss:** usou a ideia para calcular órbitas de asteroides; o texto só foi publicado depois da morte dele.
- **1965 · Cooley e Tukey:** publicaram o algoritmo para computadores. Motivação: detectar testes nucleares por sismógrafos.
- **Hoje:** `np.fft`, MATLAB, celulares, rádio digital, compressão de áudio e imagem.

### [08] De índice k para frequência em hertz

O índice k corresponde à frequência:

$$f_k = \frac{k\, f_s}{N}$$

Com $f_s = 1000$ Hz e $N = 1000$, cada k vale 1 Hz.

> **Figura:** $|X[k]|/N$ da soma $2 + 3\cos(2\pi \cdot 50t) + 1{,}5\operatorname{sen}(2\pi \cdot 120t)$: 2 em k = 0; 1,5 em k = 50 e 950; 0,75 em k = 120 e 880. Linha tracejada em k = N/2 = 500.

- **Metade de cima é espelho:** para sinal real, $|X[N-k]| = |X[k]|$. Os picos em k = 880 e 950 repetem os de 120 e 50 Hz.
- **Faixa útil:** de k = 0 até k = N/2, isto é, de 0 Hz até $f_s/2$.
- **Em NumPy:** `np.fft.rfft` calcula só essa metade; `np.fft.rfftfreq(N, 1/fs)` dá o eixo em Hz.

### [09] Ler a amplitude no gráfico

Para que o pico mostre a amplitude da senoide, na mesma unidade do sinal:

1. Dividir o módulo por N: $\dfrac{|X[k]|}{N}$
2. Multiplicar por 2 todos os pontos, exceto 0 Hz e $f_s/2$: $A_k = \dfrac{2\,|X[k]|}{N}$
3. Conferir com um sinal conhecido antes de usar o sinal do tema.

> **Figura:** espectro unilateral: 2 em 0 Hz, 3 em 50 Hz, 1,5 em 120 Hz.

---

## 02 · Parâmetros da medida

### [10] Introdução

A taxa de amostragem decide a maior frequência visível; a duração do registro decide a menor diferença de frequência que se consegue separar.

**Duas grandezas da DFT**

$$f_{\max} = \frac{f_s}{2} \qquad \Delta f = \frac{f_s}{N} = \frac{1}{T}$$

T é a duração do registro, em segundos.

### [11] Taxa de amostragem e frequência de Nyquist

Teorema da amostragem (Nyquist e Shannon): um sinal só pode ser reconstruído a partir das amostras se a taxa de amostragem for maior que o dobro da maior frequência que ele contém.

$$f_s > 2\, f_{\max}$$

| Sinal | Faixa de interesse | Taxa usual |
|---|---|---|
| Áudio de música | até 20 kHz (audição humana) | 44,1 kHz ou 48 kHz |
| Voz em telefonia | 300 Hz a 3,4 kHz | 8 kHz |
| Eletrocardiograma | 0,05 a 100 Hz | 250 a 1000 Hz (MIT-BIH: 360 Hz) |
| Temperatura do ar (INMET) | ciclo de 1 dia | 1 amostra por hora |

### [12] Resolução: registro mais longo separa frequências próximas

Sinal: soma de senoides de 50 Hz e 53 Hz, amplitude 1 cada, $f_s = 1000$ Hz. Duas componentes só aparecem separadas se a diferença entre elas for maior que cerca de $\Delta f = 1/T$.

> **Figura:** com T = 0,2 s ($\Delta f$ = 5 Hz), um só pico largo. Com T = 1 s ($\Delta f$ = 1 Hz), dois picos, em 50 e 53 Hz.

### [13] Vazamento espectral

Cosseno de amplitude 3, registro de 1 s (pontos a cada 1 Hz). Com 50 Hz, o registro tem 50 ciclos completos. Com 50,5 Hz, o registro termina no meio de um ciclo.

> **Figura:** 50 Hz: um ponto, com altura 3. 50,5 Hz: maior ponto com 1,92 e energia espalhada.

### [14] Janela de Hann

A janela multiplica o sinal por uma curva que vai suavemente a zero nas bordas. A emenda deixa de ter salto, e a energia fica concentrada perto do pico.

$$w[n] = 0{,}5 \left(1 - \cos\frac{2\pi n}{N-1}\right)$$

Com janela, divida $|X[k]|$ pela soma de $w[n]$, e não por N.

> **Figura:** sinal de 50,5 Hz multiplicado pela janela. No espectro em dB, sem janela as caudas ficam em torno de −50 dB longe do pico; com Hann caem abaixo de −100 dB a partir de cerca de 30 Hz de distância.

### [15] Aliasing: uma frequência aparece no lugar de outra

Senoide de 120 Hz amostrada a 150 Hz. A frequência de Nyquist é 75 Hz, menor que 120 Hz. As amostras são as mesmas de uma senoide de 30 Hz.

**Onde o pico aparece**

$$f_{\text{alias}} = |f_0 - m\, f_s|$$

com m inteiro que leva o resultado para 0 a $f_s/2$. Aqui: |120 − 150| = 30 Hz.

> **Figura:** senoides de 120 Hz e de 30 Hz passando pelos mesmos pontos amostrados a 150 Hz.

### [16] Reduzir a taxa sem aliasing

Sinal com 50 Hz e 400 Hz, amostrado a 1000 Hz. Reduzindo para 250 Hz (Nyquist 125 Hz), a componente de 400 Hz precisa ser removida antes, por um filtro passa-baixas.

> **Figura:** original: raias de 1 em 50 Hz e 0,8 em 400 Hz. `x[::4]`, sem filtro: 400 Hz aparece em 100 Hz. `decimate(x, 4)`: só 50 Hz.

---

## 03 · Espectrograma

### [17] Introdução

O espectro do sinal inteiro diz quais frequências existem, mas não quando aparecem. O espectrograma calcula o espectro de trechos curtos e mostra a sequência.

Trecho 1 → espectro 1, trecho 2 → espectro 2, … Cada espectro vira uma coluna do gráfico; a cor indica a amplitude.

### [18] Exemplo: os dígitos 2, 0, 2, 6 no teclado do telefone

Cada tom DTMF soma uma frequência baixa (linha do teclado) e uma alta (coluna). Trechos de 256 amostras (32 ms).

| Dígito | Baixa | Alta |
|---|---|---|
| 2 | 697 Hz | 1336 Hz |
| 0 | 941 Hz | 1336 Hz |
| 6 | 770 Hz | 1477 Hz |

> No espectro do sinal inteiro, as cinco frequências aparecem juntas e a ordem dos dígitos se perde.

### [19] Tamanho do trecho: tempo contra frequência

Um trecho de M amostras dura $M/f_s$ segundos e tem resolução $\Delta f = f_s/M$. Melhorar uma das duas piora a outra.

> **Figura:** M = 64 (8 ms, $\Delta f$ = 125 Hz): separa os tons no tempo; faixas largas. M = 1024 (128 ms, $\Delta f$ = 7,8 Hz): frequências precisas; início e fim borrados.

---

## 04 · Filtros digitais

### [20] Introdução

Um filtro altera a amplitude de cada frequência do sinal. Projetar um filtro é escolher, a partir do espectro, que faixa passa, que faixa é rejeitada e quanto.

**Na frequência, o filtro multiplica**

$$Y(f) = H(f)\, X(f)$$

$H(f)$ é a resposta em frequência do filtro.

### [21] Requisitos de um filtro real

Um filtro real não corta de forma abrupta. O requisito define três faixas e o quanto o filtro pode errar em cada uma. Exemplo: antialiasing da voz para 8 kHz.

| Faixa | Exigência |
|---|---|
| Passagem | 0 a 3,4 kHz. A amplitude pode variar no máximo 1 dB. |
| Transição | 3,4 a 4 kHz. Nada é exigido; quanto mais estreita, maior a ordem. |
| Rejeição | Acima de 4 kHz. Atenuação mínima de 40 dB. |

> **Figura:** resposta de um Chebyshev de ordem 10 que evita as regiões proibidas (abaixo de −1 dB na passagem, acima de −40 dB na rejeição).

### [22] Decibel: a unidade das atenuações

A atenuação compara a amplitude na saída com a amplitude na entrada, em escala logarítmica:

$$A_{\text{dB}} = 20 \log_{10} \frac{|Y|}{|X|}$$

A escala logarítmica cabe num mesmo gráfico fatores de 1 a 1/100 000. Somar dB equivale a multiplicar fatores: dois filtros de −20 dB em série dão −40 dB.

| dB | Fator de amplitude |
|---|---|
| 0 | 1 |
| −1 | 0,89 |
| −3 | 0,71 |
| −6 | 0,50 |
| −20 | 0,1 |
| −40 | 0,01 |
| −60 | 0,001 |

### [23] Duas famílias: FIR e IIR

| | FIR (resposta ao impulso finita) | IIR (resposta ao impulso infinita) |
|---|---|---|
| Equação | $y[n] = \sum_{i=0}^{M} b_i\, x[n-i]$ | $H(z) = \dfrac{B(z)}{A(z)} = \dfrac{b_0 + b_1 z^{-1} + \ldots}{1 + a_1 z^{-1} + \ldots}$ |
| Funcionamento | Cada saída é uma média ponderada das últimas M + 1 entradas. | Cada saída usa entradas e saídas anteriores (recursão). |
| Vantagens | Sempre estável. Pode ter fase linear: todas as frequências atrasam o mesmo tempo, e a forma do sinal se preserva. | Atinge o requisito com ordem muito menor. |
| Custo | Precisa de muitos coeficientes para transições estreitas. | Fase não linear; pode ser instável se for mal projetado. |
| SciPy | `firwin`, `kaiserord` | `butter`, `cheby1`, `iirnotch`, `buttord` |

### [24] Estabilidade: polos dentro do círculo unitário

Os polos de $H(z)$ são as raízes de $A(z)$. Cada polo p gera na resposta ao impulso um termo da forma $p^n$.

- **|p| < 1:** $p^n$ decai. Se todos os polos estão dentro do círculo, o filtro é estável.
- **|p| > 1:** $p^n$ cresce sem limite: a saída diverge, mesmo com entrada limitada.
- **Como conferir:** `sos2zpk(sos)` ou `np.roots(a)`; depois `np.abs(p) < 1` para todos.

> Mesma regra dos polos de $H(s)$ no semiplano esquerdo, transportada para tempo discreto por $z = e^{sT_s}$.

> **Figura:** Chebyshev I de ordem 4: quatro polos dentro do círculo, no semiplano direito; quatro zeros em z = −1.

### [25] Mesmo requisito, três projetos

Requisito da voz: passagem até 3,4 kHz (1 dB), 40 dB a partir de 4 kHz, $f_s$ = 44,1 kHz. A ordem mínima de cada tipo foi calculada com `scipy.signal`.

| Projeto | Ordem | Função de ordem |
|---|---|---|
| Butterworth | 32 | `buttord` |
| Chebyshev I | 10 | `cheb1ord` |
| FIR (janela de Kaiser) | 166 coef. | `kaiserord` |

A transição tem 600 Hz, cerca de 1,4 % da taxa de amostragem. Transição estreita exige ordem alta.

> **Figura:** respostas em dB entre 2,5 e 5,5 kHz: Chebyshev com ondulação na passagem; Butterworth monotônico; FIR com lóbulos na rejeição, todos abaixo de −40 dB.

### [26] Atraso: filtragem causal ou nos dois sentidos

Pulsos com ruído de 40 Hz, filtrados por um Butterworth passa-baixas de ordem 4 com corte em 10 Hz.

- **`sosfilt`:** causal: usa só amostras passadas e pode funcionar em tempo real. Atrasa o sinal; no IIR o atraso muda com a frequência e deforma o pulso.
- **`sosfiltfilt`:** filtra para a frente e depois para trás: atraso nulo e atenuação em dB dobrada. Precisa do sinal inteiro gravado; não é causal.

> **Figura:** a saída de `sosfiltfilt` fica alinhada com os pulsos originais; a de `sosfilt` aparece atrasada em cerca de 0,04 s.

---

## 05 · Em Python

### [27] Introdução

Cada etapa do projeto usa poucas funções de NumPy e SciPy. Os blocos de código desta parte seguem a ordem das etapas.

Bibliotecas: `numpy`, `scipy.signal`, `scipy.io.wavfile`, `matplotlib.pyplot`. O Google Colab já tem as três instaladas.

### [28] Espectro de amplitude

```python
import numpy as np
from scipy.io import wavfile

fs, x = wavfile.read("nota.wav")
if x.ndim == 2:
  x = x[:, 0]          # um canal só
x = x.astype(float)

N = len(x)
X = np.fft.rfft(x)
f = np.fft.rfftfreq(N, 1/fs)   # eixo em Hz
A = np.abs(X) / N
A[1:] *= 2                     # unilateral
# (se N for par, A[-1] /= 2)

import matplotlib.pyplot as plt
plt.plot(f, A)
```

- **`wavfile.read`:** devolve a taxa $f_s$ do arquivo e as amostras. Não fixe $f_s$ = 44100: confira no arquivo.
- **`ndim == 2`:** arquivo estéreo: matriz de duas colunas.
- **`astype(float)`:** amostras inteiras de 16 bits podem estourar nas contas.
- **`rfft` e `rfftfreq`:** metade útil do espectro e eixo de 0 a $f_s/2$.

### [29] Janela, aliasing e espectrograma

```python
from scipy import signal

# janela de Hann
w = np.hanning(N)
Aw = np.abs(np.fft.rfft(x * w)) / w.sum()
Aw[1:] *= 2

# aliasing: uma amostra a cada M, sem filtro
x4 = x[::4];  fs4 = fs / 4
# com filtro antialiasing
x4f = signal.decimate(x, 4)

# espectrograma
fS, tS, Sxx = signal.spectrogram(
  x, fs, window="hann", nperseg=256, noverlap=192)
plt.pcolormesh(tS, fS, 10*np.log10(Sxx + 1e-12))
```

- **`w.sum()`:** normalização da amplitude com janela.
- **`x[::4]`:** nova taxa $f_s/4$; calcule antes onde o pico deve aparecer.
- **`decimate`:** passa-baixas e redução da taxa numa só chamada.
- **`nperseg`, `noverlap`:** tamanho do trecho e sobreposição entre trechos (75 % aqui).

### [30] Projeto do filtro

```python
# requisito: passa até 3400 Hz (1 dB),
# rejeita 40 dB a partir de 4000 Hz
n, wn = signal.cheb1ord(3400, 4000,
                        gpass=1, gstop=40, fs=fs)
sos = signal.cheby1(n, 1, wn, fs=fs, output="sos")

# resposta em frequência
fH, H = signal.sosfreqz(sos, worN=4096, fs=fs)
plt.plot(fH, 20*np.log10(np.abs(H)))

# polos (estabilidade)
z, p, k = signal.sos2zpk(sos)
print(np.all(np.abs(p) < 1))   # True

# versão FIR
m, beta = signal.kaiserord(40, 600/(fs/2))
h = signal.firwin(m, 3700,
  window=("kaiser", beta), fs=fs)
```

- **`cheb1ord`, `buttord`:** ordem mínima e frequência de corte para o requisito.
- **`fs=fs`:** frequências em Hz. Sem `fs`, a SciPy espera fração da frequência de Nyquist.
- **`output="sos"`:** seções de 2ª ordem: evita erro numérico em ordem alta.
- **`firwin`:** FIR com corte no meio da transição.

### [31] Exemplo completo: eletrocardiograma simulado

Batimentos a 1,2 Hz (72 bpm), variação lenta da linha de base em 0,15 Hz e interferência da rede em 60 Hz, $f_s$ = 360 Hz. Filtros: passa-altas Butterworth de 0,5 Hz e rejeita-faixa em 60 Hz (Q = 30).

> **Figura:** no tempo, depois dos filtros a linha de base fica plana e sem a oscilação de 60 Hz. No espectro (com janela de Hann), a atenuação medida em 60 Hz é de −79 dB.

### [32] Conferências antes de entregar

| Sintoma | Causa provável | Correção |
|---|---|---|
| Picos em posições estranhas | Eixo em índice k ou $f_s$ errado | `rfftfreq(N, 1/fs)` com $f_s$ lido do arquivo |
| Amplitudes 1000 vezes maiores ou pela metade | Faltou dividir por N ou o fator 2 | A = 2\|X\|/N (ou /soma da janela) |
| Pico enorme em 0 Hz esconde o resto | Componente contínua | `x - x.mean()` antes da FFT |
| Erro de dimensão ao ler .wav | Arquivo estéreo | `x[:, 0]` |
| Saída do filtro com valores enormes | IIR de ordem alta em (b, a) | `output="sos"` e `sosfilt` |
| Corte do filtro no lugar errado | Faltou `fs=` no projeto | passar `fs=fs` em todas as funções |
