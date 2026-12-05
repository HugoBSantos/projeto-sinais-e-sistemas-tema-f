# Projeto 2 · Análise espectral e filtragem de sinais

CESUPA · Sinais e Sistemas · 2026.2 · Prof. **Fábio Araújo** · Turma EC6MA

**Projeto em grupo · valor 6,0 pontos**

> **Instruções.** Projeto em grupos de até 4 integrantes, desenvolvido em Python com NumPy, SciPy e Matplotlib (Google Colab ou instalação local). A entrega é composta por código, relatório técnico e apresentação com arguição. As regras de consulta e de uso de inteligência artificial estão na seção 7.

## 1. Objetivo

Obter e interpretar o espectro de um sinal real com a Transformada Discreta de Fourier (DFT), calculada pelo algoritmo FFT, usar o espectro para responder a uma pergunta concreta sobre o sinal e projetar um filtro digital que atenda a requisitos definidos a partir desse espectro.

Ao final do projeto, o grupo deve ser capaz de:

1. Calcular o espectro de amplitude de um sinal amostrado, com o eixo de frequência em hertz e as amplitudes na mesma unidade do sinal.
2. Relacionar os coeficientes da Série de Fourier de tempo discreto (SFTD) com o resultado da FFT de uma sequência periódica.
3. Escolher a taxa de amostragem e a duração do registro, justificando-as pela frequência de Nyquist e pela resolução em frequência.
4. Reconhecer o vazamento espectral e o aliasing, explicar por que acontecem e mostrar como reduzi-los.
5. Usar o espectrograma para acompanhar como o conteúdo de frequência de um sinal muda ao longo do tempo.
6. Reduzir a taxa de amostragem de um sinal sem aliasing, com filtro antialiasing.
7. Especificar, projetar e validar um filtro digital FIR ou IIR, comparando o sinal e o espectro antes e depois da filtragem.

## 2. Conceitos e funções de apoio

Esta seção reúne o que o grupo precisa para montar o código. O sinal $x(t)$ é amostrado com taxa $f_s$ (amostras por segundo), gerando $N$ amostras $x[n] = x(n/f_s)$, com $n = 0, 1, \ldots, N-1$.

**DFT.** Os $N$ valores

$$X[k] = \sum_{n=0}^{N-1} x[n]\, e^{-j2\pi kn/N}, \qquad k = 0, 1, \ldots, N-1$$

medem quanto de cada frequência existe no sinal. A FFT é um algoritmo que calcula a DFT com cerca de $N \log_2 N$ operações, em vez de $N^2$. Em NumPy: `np.fft.fft` (todas as frequências) ou `np.fft.rfft` (só as frequências de 0 a $f_s/2$, usada para sinais reais).

**Frequência de cada ponto.** O índice $k$ corresponde à frequência $f_k = k\,f_s/N$, em Hz. A função `np.fft.rfftfreq(N, 1/fs)` devolve esse eixo pronto.

**Resolução em frequência.** Dois pontos vizinhos do espectro estão separados por

$$\Delta f = \frac{f_s}{N} = \frac{1}{T}, \qquad T = \text{duração do registro, em segundos.}$$

Um registro de 2 s distingue componentes separadas por 0,5 Hz; um registro de 0,1 s, apenas componentes separadas por 10 Hz.

**Frequência de Nyquist.** A maior frequência que pode ser representada sem ambiguidade é $f_s/2$. Uma componente acima de $f_s/2$ aparece no espectro em outra frequência (aliasing). Para uma senoide de frequência $f_0$ entre $f_s/2$ e $f_s$, o pico aparece em $f_s - f_0$.

**Amplitude.** Para ler no gráfico a amplitude de cada senoide, divida $|X[k]|$ por $N$ e multiplique por 2 todos os pontos, exceto o de 0 Hz (componente contínua) e o de $f_s/2$. O fator 2 aparece porque cada cosseno real se divide em duas exponenciais, uma em $+f$ e outra em $-f$, e o espectro unilateral mostra só a parte positiva.

**Relação com a SFTD.** Se $x[n]$ é periódica de período $N_0$ e a FFT é calculada sobre exatamente um período ($N = N_0$), os coeficientes da SFTD são

$$c_k = \frac{X[k]}{N_0}.$$

**Vazamento espectral e janela.** A FFT trata o trecho registrado como se ele se repetisse indefinidamente. Quando o registro não contém um número inteiro de ciclos de uma componente, a emenda entre o fim e o começo do trecho cria uma descontinuidade, e a energia dessa componente se espalha pelas frequências vizinhas. Multiplicar o sinal por uma janela que vai suavemente a zero nas bordas, como a de Hann (`np.hanning(N)` ou `scipy.signal.windows.hann`), reduz esse espalhamento. Com janela, divida $|X[k]|$ pela soma dos valores da janela, e não por $N$.

**Espectrograma.** Divide o sinal em trechos curtos e calcula o espectro de cada trecho. O resultado é um gráfico de frequência versus tempo, em que a cor indica a amplitude. Em SciPy: `scipy.signal.spectrogram`; em Matplotlib: `plt.specgram`.

**Decibel.** Atenuações de filtro são dadas em decibéis: $A_{\text{dB}} = 20 \log_{10}\left(|X_{\text{saída}}| / |X_{\text{entrada}}|\right)$. Uma atenuação de 20 dB reduz a amplitude a 1/10; 40 dB, a 1/100.

**Requisitos de um filtro.** Um filtro real tem três faixas: a faixa de passagem, em que a amplitude pode variar no máximo um valor dado (por exemplo, 1 dB); a faixa de transição; e a faixa de rejeição, em que a atenuação deve ser no mínimo um valor dado (por exemplo, 40 dB). Quanto mais estreita a transição e maior a atenuação exigida, maior a ordem do filtro.

**FIR e IIR.** Um filtro FIR calcula cada saída só com amostras da entrada: $y[n] = \sum_{i=0}^{M} b_i\, x[n-i]$. É sempre estável e pode ter fase linear, mas precisa de mais coeficientes. Um filtro IIR também usa saídas anteriores, com função de transferência $H(z) = B(z)/A(z)$. Atinge o mesmo requisito com ordem bem menor, mas só é estável se todos os polos (raízes de $A(z)$) estiverem dentro do círculo unitário $|z| < 1$.

**Funções de projeto em SciPy** (módulo `scipy.signal`). Ordem mínima para um requisito: `buttord`, `cheb1ord` (IIR) e `kaiserord` (FIR). Projeto: `butter` e `cheby1` com `output='sos'`, `iirnotch` para rejeitar uma frequência isolada, `firwin` para FIR. Resposta em frequência: `sosfreqz` ou `freqz`. Aplicação: `sosfilt` (causal, introduz atraso) ou `sosfiltfilt` (filtra nos dois sentidos, sem atraso de fase, possível só com o sinal já gravado). Redução da taxa de amostragem com filtro antialiasing: `decimate`.

**Leitura de arquivos.** Áudio em .wav: `scipy.io.wavfile.read` devolve a taxa de amostragem e as amostras. Se o arquivo for estéreo, use um só canal. Tabelas em .csv: `numpy.loadtxt` ou `pandas.read_csv`.

## 3. Temas

Cada grupo escolhe um tema diferente, registrado com o professor por ordem de chegada. Outros temas podem ser propostos, desde que o sinal tenha componentes de frequência identificáveis e uma pergunta que o espectro responda.

| Tema | Sinal e fonte | Pergunta que o espectro deve responder |
|---|---|---|
| A. Afinação de instrumento | Notas de violão, teclado ou flauta gravadas pelo grupo com o celular (.wav) | Qual a frequência fundamental de cada nota, quanto ela difere da frequência teórica da nota e quais harmônicos aparecem? |
| B. Discagem por tons (DTMF) | Tons de teclado telefônico gerados em Python ou gravados de um telefone | Qual sequência de dígitos foi discada? Cada dígito é a soma de duas senoides, uma de 697 a 941 Hz e outra de 1209 a 1633 Hz. |
| C. Eletrocardiograma | Registro do banco público MIT-BIH Arrhythmia Database (PhysioNet), lido com a biblioteca wfdb | Qual a frequência cardíaca do paciente e em que frequência está a interferência da rede elétrica? |
| D. Vibração de máquina | Acelerômetro do celular (aplicativo gratuito phyphox) apoiado sobre ventilador, máquina de lavar ou motor | Qual a frequência de rotação da máquina, em Hz e em rotações por minuto, e como ela muda entre as velocidades do aparelho? |
| E. Voz humana | Vogais sustentadas gravadas pelos integrantes (.wav) | Qual a frequência fundamental da voz de cada integrante e em que faixas de frequência a energia se concentra em cada vogal? |
| **F. Temperatura em Belém** | Dados horários de uma estação automática do INMET (portal BDMEP) de pelo menos 60 dias | Que ciclos aparecem na temperatura (diário, meio dia) e qual a amplitude de cada um, em °C? |
| G. Ciclo solar | Número médio mensal de manchas solares, série pública do SILSO (Observatório Real da Bélgica) | Qual o período do ciclo de atividade solar, em anos, e com que resolução o espectro permite estimá-lo? |
| H. Ruído de ventilador ou motor | Som de ventilador, secador ou cooler de computador gravado pelo celular (.wav) | Qual a frequência de passagem das pás e como ela se relaciona com a rotação e o número de pás? |

Cada tema tem também um requisito de filtragem, usado nas etapas 4.7 e 4.8. Os valores podem ser ajustados pelo grupo ao sinal medido, com justificativa no relatório.

| Tema | Filtro pedido | Requisito mínimo |
|---|---|---|
| A. Afinação | Passa-faixa que isola a fundamental de uma nota | Atenuação de pelo menos 30 dB no 2º harmônico |
| B. DTMF | Banco de 8 passa-faixas, um por frequência da tabela DTMF, usado para decodificar os dígitos | Atenuação de pelo menos 30 dB na frequência vizinha da mesma linha ou coluna |
| C. Eletrocardiograma | Passa-altas para retirar a variação lenta da linha de base e rejeita-faixa em 60 Hz | Passa-altas: corte próximo de 0,5 Hz. Rejeita-faixa: pelo menos 30 dB em 60 Hz e no máximo 3 dB de perda fora de 57 a 63 Hz |
| D. Vibração | Passa-faixa em torno da frequência de rotação | Atenuação de pelo menos 30 dB a partir do 3º harmônico da rotação |
| E. Voz | Antialiasing para levar o áudio a 8 kHz, taxa usada em telefonia | Passagem até 3,4 kHz com no máximo 1 dB de variação; pelo menos 40 dB a partir de 4 kHz |
| **F. Temperatura** | Passa-baixas que retira o ciclo diário e mantém a tendência de vários dias | Passagem até 0,3 ciclo por dia; pelo menos 30 dB a partir de 0,8 ciclo por dia |
| G. Ciclo solar | Passa-baixas que suaviza a série mensal e mantém o ciclo de cerca de 11 anos | Atenuação de pelo menos 30 dB para períodos menores que 2 anos |
| H. Ventilador | Passa-faixa em torno da frequência de passagem das pás | Atenuação de pelo menos 30 dB no ruído fora da faixa escolhida |

## 4. Etapas obrigatórias

As etapas abaixo valem para todos os temas e devem aparecer, nesta ordem, no código e no relatório.

### 4.1 Validação com sinais conhecidos

Antes de analisar o sinal do tema, o grupo confere o próprio código com sinais cujo espectro é conhecido.

a) Gere a sequência periódica $x[n] = 1 + 2\cos\left(\dfrac{\pi n}{4}\right) + \sin\left(\dfrac{\pi n}{2}\right)$, de período $N_0 = 8$. Calcule os coeficientes $c_k$ da SFTD pela fórmula da soma, com um laço em Python, e compare com `np.fft.fft(x)/8`. Apresente os 8 coeficientes das duas formas numa tabela.

b) Gere $x(t) = 2 + 3\cos(2\pi \cdot 50\,t) + 1{,}5\,\sin(2\pi \cdot 120\,t)$ com $f_s = 1000$ Hz durante 1 s. Trace o espectro de amplitude unilateral e confirme que os picos aparecem nas frequências e com as amplitudes da expressão.

### 4.2 Aquisição e descrição do sinal do tema

Informe a origem dos dados, a taxa de amostragem $f_s$, o número de amostras $N$, a duração $T$, a frequência de Nyquist $f_s/2$ e a resolução $\Delta f$. Justifique se $f_s$ e $T$ são suficientes para responder à pergunta do tema. Mostre o gráfico do sinal no tempo, com eixos e unidades.

### 4.3 Espectro de amplitude

Trace o espectro unilateral do sinal do tema, com o eixo em Hz (ou na unidade adequada ao tema, como ciclos por dia) e a amplitude na unidade do sinal. Remova a componente contínua quando ela esconder os demais picos e diga que fez isso. Monte uma tabela com os picos principais: frequência, amplitude e o que cada um representa no sinal real.

### 4.4 Vazamento espectral e resolução

a) Escolha um trecho do sinal do tema (ou uma senoide sintética) e compare o espectro sem janela e com a janela de Hann. Explique a diferença observada.

b) Repita o espectro com um registro mais curto e mostre o efeito sobre a resolução: os picos ficam mais largos e componentes próximas deixam de ser separadas.

### 4.5 Espectrograma

Trace o espectrograma do sinal e comente o que muda ao longo do tempo. Para os temas F e G, em que a análise de uma série longa é mais adequada, o espectrograma pode ser substituído pela comparação do espectro de dois períodos diferentes da série (por exemplo, dois meses ou duas décadas).

### 4.6 Amostragem e aliasing

a) Justifique a taxa de amostragem original do sinal pela maior frequência de interesse do tema.

b) Reduza a taxa de amostragem tomando uma amostra a cada $M$ (por exemplo, `x[::M]`), sem filtrar antes, de modo que uma componente conhecida fique acima da nova frequência de Nyquist. Calcule antes em que frequência o pico deve aparecer e confira no espectro.

c) Repita a redução com filtro antialiasing (`scipy.signal.decimate` ou o filtro do tema E) e compare os dois espectros.

### 4.7 Especificação e projeto do filtro

a) A partir do espectro obtido em 4.3, escreva os requisitos do filtro do tema: tipo, frequências das faixas de passagem e de rejeição, variação máxima na passagem e atenuação mínima na rejeição.

b) Calcule a ordem mínima e projete duas versões que atendam ao requisito: um IIR (Butterworth ou Chebyshev) e um FIR. Compare as duas pela ordem, pelo número de coeficientes e pelo atraso.

c) Trace a resposta em frequência (módulo em dB e fase) de cada versão, marcando no gráfico os limites do requisito. Para o IIR, mostre os polos no plano $z$ e confirme que estão dentro do círculo unitário.

### 4.8 Validação antes e depois da filtragem

Aplique a versão escolhida ao sinal do tema. Mostre o sinal no tempo e o espectro antes e depois, sobrepostos no mesmo gráfico. Meça a atenuação obtida nas componentes que deviam ser removidas e confira se o requisito foi atendido. Informe se usou filtragem causal ou nos dois sentidos e o efeito disso no atraso do sinal.

### 4.9 Resposta à pergunta do tema

Responda à pergunta da tabela de temas com os valores obtidos, indicando a incerteza que vem da resolução $\Delta f$. Compare com um valor de referência (frequência teórica da nota, tabela DTMF, frequência cardíaca medida no pulso, rotação informada pelo fabricante, período publicado do ciclo solar) e discuta a diferença.

## 5. Entregáveis

1. **Código:** um notebook (.ipynb) ou script (.py) que roda do início ao fim sem erro e gera todas as figuras do relatório. Comentários curtos explicam o que cada bloco faz. Os arquivos de dados vão junto, ou o código os baixa de um endereço público.
2. **Relatório técnico em PDF**, de 6 a 10 páginas: capa com título, tema e nomes completos; introdução (sinal e pergunta); dados e parâmetros de aquisição; resultados das etapas 4.1 a 4.9, com figuras numeradas e legendadas; conclusão com a resposta à pergunta e as limitações da análise; referências em ABNT.
3. **Apresentação de 12 minutos**, seguida de até 5 minutos de arguição. Na apresentação, o grupo executa o código ao vivo, e o professor pede uma alteração na hora (por exemplo, a duração do registro, a janela, a taxa de amostragem ou a frequência de corte do filtro). Todos os integrantes falam e respondem perguntas.

Os três arquivos (código, dados e relatório) são enviados no Google Classroom por um integrante, em uma pasta compactada com o nome do tema.

## 6. Critérios de avaliação

A apresentação concentra 3,4 dos 6,0 pontos. A arguição é individual: cada integrante recebe a própria nota nesse critério.

| Critério | O que se avalia | Pontos |
|---|---|---|
| **Apresentação: demonstração do código** | O código roda ao vivo; o grupo faz a alteração pedida e explica o efeito no espectro e no sinal filtrado | 0,8 |
| **Apresentação: explicação dos resultados** | Leitura correta dos gráficos; relação entre os picos e o fenômeno real; justificativa dos requisitos do filtro; resposta à pergunta do tema | 1,0 |
| **Apresentação: arguição individual** | Cada integrante explica, com as próprias palavras, um trecho do código e um conceito do projeto | 1,2 |
| **Apresentação: organização** | Tempo de 12 minutos respeitado; slides legíveis, com eixos e unidades; divisão da fala entre os integrantes | 0,4 |
| Código | Validação do item 4.1 correta (0,3); análise espectral com eixo em Hz, amplitudes e janela corretos (0,4); filtro projetado e aplicado corretamente (0,4); código executável do início ao fim (0,1) | 1,2 |
| Relatório | Justificativa de $f_s$, $T$, $\Delta f$ e experimento de aliasing (0,3); tabela de picos interpretada (0,2); vazamento e resolução (0,2); especificação e projeto do filtro (0,4); validação antes e depois (0,2); estrutura e referências (0,1) | 1,4 |
| **Total** | | **6,0** |

## 7. Regras

- Temas não se repetem entre grupos; em caso de conflito, vale o registro mais antigo.
- É permitido consultar os materiais da disciplina disponíveis no Google Classroom, a bibliografia da disciplina e a documentação oficial de NumPy, SciPy e Matplotlib.
- Ferramentas de inteligência artificial podem ser usadas como apoio para escrever e corrigir o código, desde que o relatório informe, numa seção “Uso de IA”, qual ferramenta foi usada e em quais partes. A interpretação dos resultados e o texto do relatório são do grupo. Na arguição, cada integrante deve explicar qualquer trecho do código entregue; trecho que o grupo não consiga explicar não pontua no critério correspondente.
- Integrante ausente na apresentação sem justificativa recebe zero nos critérios da apresentação; os critérios de código e relatório seguem a nota do grupo.
- Trechos copiados sem citação, ou códigos e relatórios iguais entre grupos, recebem nota zero.
