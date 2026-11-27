# CAD Orientado a Agentes de IA: Modelagem e Controle de Mecanismos

Repositório público oficial dos códigos de simulação, modelos, visualizadores
interativos e arquivos de configuração que acompanham a 1.ª edição do livro
*CAD Orientado a Agentes de IA: Modelagem e Controle de Mecanismos*, de
Gustavo Cardoso Pimentel, Fabiano Barros de Oliveira, Guilherme Esteves Sousa,
Christian Mariani Lucas dos Santos e Káhio Henrique Domingos Rocha (2026).

## Estrutura

```text
codigo/     scripts Python, dados reproduzíveis, MJCF e visualizador 3D interativo em WebGL (caps. 3 a 10)
cad-mcp/    contrato AGENTS.md, opencode.json e extrator inercial Fusion -> MJCF (cap. 8 e ap. B)
```

Consulte também [`codigo/README.md`](codigo/README.md) e
[`cad-mcp/README.md`](cad-mcp/README.md) para detalhes de saída esperada e uso.

## Artefatos disponíveis

| Caminho | Capítulo / Apêndice | Função | Dependências |
|---|---|---|---|
| `codigo/cinematica_biela_manivela.py` | Cap. 3 | Cinemática analítica do biela-manivela deslocado | NumPy, Matplotlib |
| `codigo/cinematica_quatro_barras.py` | Cap. 3 | Grashof, Weierstrass, velocidades, acelerações e ângulo de transmissão | NumPy, Matplotlib |
| `codigo/mjcf/quatro_barras.xml` | Cap. 4 | Modelo MuJoCo do quadrilátero com junta de corte | MuJoCo |
| `codigo/ga.py` | Cap. 5 | Algoritmo genético de codificação real com cache e penalidade pré-simulação | Biblioteca padrão |
| `codigo/sintonia_mcp.py` | Cap. 5 | Harness determinístico de sintonia do CTC (Delassus RK4 e `--mujoco` opcional) | Biblioteca padrão |
| `codigo/sintonia_ga.py` | Cap. 5 | Reproduz a Tabela 5.1 (linhas base + GA) e variantes dos Exercícios 5 e 6 | Biblioteca padrão |
| `codigo/sintese_quatro_barras.py` | Cap. 5 | Síntese dimensional do quadrilátero articulado (Tabela 5.2) | Biblioteca padrão |
| `codigo/resultados*.json` | Cap. 5 | Resultados consolidados usados como referência nas tabelas do Capítulo 5 | JSON |
| `codigo/modelo_2r.py` | Caps. 6 e 9 | Dinâmica, regressor e mínimos quadrados do manipulador planar 2R | Biblioteca padrão |
| `codigo/identificacao_2r.py` | Cap. 6 | Identificação com trajetória rica/pobre e análise de extrapolação | Biblioteca padrão |
| `codigo/estudo_caso_2r.py` | Caps. 7 e 9 | Comparação PD+g, CTC, ADP e CTC+R com carga variável e Monte Carlo | Biblioteca padrão |
| `codigo/protese_joelho.py` | Cap. 9 | Prótese ativa de joelho de 1 GDL com impedância e máquina de estados | Biblioteca padrão |
| `codigo/Clock-1-BrianLaws.html` | Cap. 10 | Visualizador 3D interativo em WebGL do *Wooden Clock 1* com exportação `.glb` | Navegador moderno |
| `cad-mcp/AGENTS.md` | Cap. 8 e Ap. B | Contrato de engenharia portável para modelagem CAD via MCP | OpenCode + Autodesk Fusion |
| `cad-mcp/opencode.json` | Cap. 8 e Ap. E | Configuração declarativa do cliente OpenCode (`127.0.0.1:8765/mcp`) | OpenCode |
| `cad-mcp/INSTALACAO.md` | Ap. E | Guia prático de instalação e configuração no Windows 11/macOS (ref. nov/2026) | OpenCode + Autodesk Fusion |
| `cad-mcp/extrair_inercia_mjcf.py` | Cap. 8 | Extração de massa, centro de massa e inércia da API do Fusion para MJCF | `adsk.core` / `adsk.fusion` |

## Requisitos e execução

Python 3.10 ou superior. Os scripts dos capítulos **5, 6, 7 e 9** dependem
apenas da **biblioteca padrão do Python**, permitindo reproduzir as tabelas sem
instalação de pacotes externos. Para os gráficos do Capítulo 3 (ou validação XML
opcional em `sintonia_mcp.py --mujoco`):

```bash
pip install numpy matplotlib
pip install mujoco          # opcional para sintonia_mcp.py --mujoco e Cap. 4
```

Execução individual na pasta `codigo/`:

```bash
cd codigo
python cinematica_biela_manivela.py
python cinematica_quatro_barras.py
python sintonia_mcp.py
python sintonia_ga.py
python sintese_quatro_barras.py
python identificacao_2r.py
python estudo_caso_2r.py
python protese_joelho.py
```

Para inspecionar o visualizador 3D interativo do Capítulo 10, abra
`codigo/Clock-1-BrianLaws.html` diretamente em qualquer navegador moderno com
suporte a WebGL.

> **Nota metodológica:** os estudos de caso dos capítulos 5, 7 e 9 são
> **simulações computacionais determinísticas** usadas para comparar estratégias
> de modelagem e controle sob condições idênticas; não constituem ensaios
> experimentais de bancada nem evidência clínica.

## Créditos e licença

- **Scripts originais e artefatos do livro:** Gustavo Cardoso Pimentel,
  Fabiano Barros de Oliveira, Guilherme Esteves Sousa, Christian Mariani Lucas
  dos Santos e Káhio Henrique Domingos Rocha — licenciados sob
  [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/).
- **Referências externas utilizadas nos exemplos:**
  - *Wooden Clock 1*, de Brian Law (<https://woodenclocks.co.uk/clock-1/>) — geometria de referência do visualizador `codigo/Clock-1-BrianLaws.html`;
  - Skill *Anatomy*, de Ryan (`@wheresryan22`, <https://github.com/wheresryan22/anatomy>);
  - Servidor `autodesk-fusion-mcp` (<https://github.com/frankhommers/autodesk-fusion-mcp>).
