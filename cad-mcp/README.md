# Artefatos para acoplamento CAD via MCP (Capítulo 8, Apêndice B e Apêndice E)

Arquivos de referência e modelo portável de contrato de engenharia para acoplar
agentes de IA a sistemas CAD via MCP, conforme o Capítulo 8 (*Do texto ao CAD:
agentes de IA acoplados ao Fusion 360 via MCP*) e os Apêndices B e E.

## Conteúdo

- `INSTALACAO.md` — guia prático de instalação e configuração testado em
  Windows 11 com Autodesk Fusion 360, `autodesk-fusion-mcp` v1.6.0 e OpenCode
  Desktop (novembro de 2026; espelho do Apêndice E).
- `opencode.json` — configuração declarativa do cliente OpenCode apontando para
  o servidor MCP local (`http://127.0.0.1:8765/mcp`, Listagem E.2).
- `AGENTS.md` — contrato completo de engenharia com conversão obrigatória de
  unidades, introspecção da API, boas práticas B-Rep, validação visual e limites
  de atuação (Listagem B.1).
- `extrair_inercia_mjcf.py` — rotina em `adsk.fusion` para converter massa (kg),
  centro de massa (cm -> m) e momentos principais de inércia (kg·cm² -> kg·m²)
  em elementos `<inertial>` do formato MJCF/MuJoCo (Seção 8.4.2 / Listagem 8.2).

## Uso rápido

Consulte o passo a passo completo por plataforma em [`INSTALACAO.md`](INSTALACAO.md):

1. Instale e ative o servidor MCP no CAD (no ambiente de referência:
   `AutodeskFusionMCP` v1.6.0, respondendo em `http://127.0.0.1:8765/health`).
2. Copie `opencode.json` e `AGENTS.md` para a raiz da pasta do seu projeto CAD.
3. Abra o diretório no cliente de agente, confirme a conexão (`/mcps`) e envie
   o enunciado paramétrico com critérios objetivos de verificação.
4. Para fechar o fluxo *CAD -> MJCF -> simulação -> sintonia*, execute
   `extrair_inercia_mjcf.py` na sessão ativa do Fusion e transfira os blocos
   `<inertial>` para o modelo XML do MuJoCo.

## Adaptando para outro CAD ou outro agente

O modelo de `AGENTS.md` é portável (Quadro B.1 do livro): ao trocar de CAD
(SolidWorks, FreeCAD, Onshape, AutoCAD), atualize a unidade bruta interna da
API e as chamadas de execução/captura mantendo a verificação numérica e visual;
ao trocar de cliente de agente (Claude Code, Cursor, OpenCode, Antigravity),
ajuste apenas o nome do arquivo de regras e os nomes exatos das ferramentas do
servidor MCP ativo.
