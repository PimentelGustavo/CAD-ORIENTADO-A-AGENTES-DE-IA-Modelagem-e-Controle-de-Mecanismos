# Código do livro

Scripts e artefatos interativos que acompanham os capítulos 3 a 10 no repositório
público do livro
(<https://github.com/PimentelGustavo/CAD-ORIENTADO-A-AGENTES-DE-IA-Modelagem-e-Controle-de-Mecanismos>).
Os scripts de simulação usam unidades do SI (metros, radianos, segundos) e podem
ser executados individualmente. Os arquivos de configuração, guia de instalação
e contrato de engenharia do Capítulo 8 e dos Apêndices B e E (`AGENTS.md`,
`opencode.json`, `INSTALACAO.md` e `extrair_inercia_mjcf.py`) ficam em
`../cad-mcp/`.

## Requisitos

- Python 3.10 ou superior.
- Para o capítulo 3 (`matplotlib`):

```bash
pip install numpy matplotlib
pip install mujoco          # opcional em sintonia_mcp.py (--mujoco)
```

- Para os capítulos **5, 6, 7 e 9**, **nenhuma dependência externa**: os scripts usam
  apenas a biblioteca padrão. Eles foram escritos assim para que os números do
  livro possam ser reproduzidos em qualquer instalação de Python.

## Arquivos

| Arquivo | Capítulo | Função | Dependências |
|---|---|---|---|
| `cinematica_biela_manivela.py` | 3 | posição, velocidade e aceleração do biela-manivela deslocado; gráficos | NumPy, Matplotlib |
| `cinematica_quatro_barras.py` | 3 | classificação de Grashof, Weierstrass, velocidades, acelerações e ângulo de transmissão | NumPy, Matplotlib |
| `mjcf/quatro_barras.xml` | 4 | modelo MuJoCo do quadrilátero com junta de corte | MuJoCo |
| `ga.py` | 5 | algoritmo genético de codificação real com cache e restrição pré-simulação | biblioteca padrão |
| `sintonia_mcp.py` | 5 | harness determinístico de sintonia do CTC (Delassus RK4 em Python puro e `--mujoco` opcional) | biblioteca padrão |
| `sintonia_ga.py` | 5 | reproduz a Tabela 5.1 (linhas base + GA com 70 e 200 aval.) e variantes dos Exercícios 5 e 6 | biblioteca padrão |
| `sintese_quatro_barras.py` | 5 | síntese dimensional do quadrilátero articulado (Tabela 5.2) | biblioteca padrão |
| `modelo_2r.py` | 6 e 9 | módulo compartilhado do 2R: dinâmica, regressor, mínimos quadrados e utilidades | biblioteca padrão |
| `identificacao_2r.py` | 6 | identificação do 2R com trajetória rica e pobre; extrapolação | biblioteca padrão |
| `estudo_caso_2r.py` | 7 e 9 | comparação PD+g, CTC, ADP e CTC+R com carga variável | biblioteca padrão |
| `protese_joelho.py` | 9 | prótese de joelho de 1 GDL com impedância e máquina de estados | biblioteca padrão |
| `Clock-1-BrianLaws.html` | 10 | visualizador 3D interativo em WebGL do *Wooden Clock 1* com exportação `.glb` | navegador moderno |

## Execução

```bash
# Capítulo 3
python cinematica_biela_manivela.py
python cinematica_quatro_barras.py

# Capítulo 5
python sintonia_mcp.py                # linhas de base da Tabela 5.1
python sintonia_ga.py                 # Tabela 5.1 completa e resultados dos Exercícios 5 e 6
python sintese_quatro_barras.py       # síntese dimensional do quadrilátero (Tabela 5.2)

# Capítulo 6
python identificacao_2r.py

# Capítulos 7 e 9
python estudo_caso_2r.py

# Capítulo 9
python protese_joelho.py
```

Os dois primeiros scripts imprimem os valores dos exemplos do Capítulo 3 e
salvam uma figura (`biela_manivela.png`, `quatro_barras.png`). O terceiro grava
`resultados.json` com as métricas de cada candidato.

## Resultados reproduzíveis

Os scripts dos capítulos 5, 6 e 9 são determinísticos. `sintonia_ga.py`
usa as sementes de 2026 a 2045 e reproduz a Tabela 5.1; `sintese_quatro_barras.py`
reproduz a Tabela 5.2. `identificacao_2r.py` usa a
semente 2026 e imprime as Tabelas 6.2 e 6.3 do livro; `estudo_caso_2r.py`
imprime as Tabelas 9.2 e 9.3; `protese_joelho.py` imprime a Tabela 9.5. Os
valores podem variar na última casa por diferenças de versão do Python, mas as
conclusões não.

Saída esperada de `identificacao_2r.py` (resumo):

```text
trajetória rica:  cond(Phi) = 23.9, cond(Phi^T Phi) = 569;   RMS din = 0.0009 N.m (0.4%)
trajetória pobre: cond(Phi) = 6.15e+03, cond(Phi^T Phi) = 3.78e+07; RMS din = 0.2198 N.m (95.2%)
extrapolação: estruturado 0.0006 N.m; polinômio 1.0985 N.m; GP 0.3041 N.m
```

Saída esperada de `estudo_caso_2r.py` (resumo):

```text
Ensaio nominal (Tabela 9.2):
  PD+g     RMS>5s = 11.232 graus   |u|max = 19.39 N.m
  CTC      RMS>5s = 44.342 graus   |u|max = 15.02 N.m
  CTC-eq   RMS>5s = 14.123 graus   |u|max = 18.60 N.m
  ADP      RMS>5s =  0.726 graus   |u|max = 17.00 N.m
  CTC+R    RMS>5s =  1.334 graus   |u|max = 17.06 N.m  (regime 6-10 s: 0.011 graus)
  CTC-eq+R RMS>5s =  0.639 graus   |u|max = 17.06 N.m  (regime 6-10 s: 0.007 graus)

Monte Carlo OOD N=10 (Tabela 9.3):
  PD+g     RMS>5s = 33.27 +- 27.78 graus
  CTC-eq   RMS>5s = 18.21 +-  6.99 graus
  ADP      RMS>5s =  1.03 +-  0.08 graus
  CTC-eq+R RMS>5s =  3.26 +-  1.07 graus
```

Saída esperada de `protese_joelho.py` (resumo):

```text
ganhos fixos: RMS total 4.56 graus, pico 7.93 graus, torque 10.2 N.m
agendada:     RMS total 4.77 graus, pico 9.55 graus, torque 10.3 N.m
agendada+R:   RMS total 2.56 graus, pico 7.37 graus, torque 11.8 N.m
```

## Papel do servidor MCP

O harness **não** usa o servidor MCP para a varredura. Ele roda localmente
porque precisa de milhares de passos determinísticos com ganhos diferentes.
O servidor `mujoco-mcp` entra depois, para inspecionar e visualizar o
candidato escolhido, com as ferramentas nativas:

| Ferramenta | Uso no fluxo |
|---|---|
| `create_scene` | criar a cena do quadrilátero |
| `reset_simulation` | voltar à configuração inicial entre ensaios |
| `set_joint_positions` | impor a condição inicial |
| `step_simulation` | avançar a simulação durante a inspeção |
| `get_state` | ler `qpos`, `qvel` e sensores |
| `execute_command` | interação em linguagem natural (não usar para a varredura) |

O agente lê `resultados.json`, escolhe a região promissora e propõe o próximo
lote; o engenheiro define pesos, restrições e o critério de aceitação.

## Observações

- O modelo MJCF já nasce montado: a configuração `qpos = 0` corresponde a
  $\theta_1 = 40^\circ$, $\theta_2 = 30{,}576^\circ$ e
  $\theta_3 = 74{,}563^\circ$.
- A gravidade atua no plano do mecanismo (`0 -9.81 0`), de modo que o CTC
  precisa compensar o peso dos elos.
- O passo de integração é $\Delta t = 0{,}5$ ms e `solref = 0.002 1`, o que
  satisfaz $\tau_c \gtrsim 2\Delta t$.
- Por padrão, `sintonia_mcp.py`, `sintonia_ga.py` e `sintese_quatro_barras.py`
  rodam integralmente na biblioteca padrão do Python (sem exigir MuJoCo); a
  flag `--mujoco` em `sintonia_mcp.py` permanece disponível para validar o
  modelo diretamente no motor XML quando o pacote estiver instalado.
- Os estudos de caso dos capítulos 5, 7 e 9 são **simulações**. Não há dados
  experimentais de bancada no repositório; os resultados servem para comparar
  estratégias sob as mesmas condições, não como evidência clínica ou de
  campo.
