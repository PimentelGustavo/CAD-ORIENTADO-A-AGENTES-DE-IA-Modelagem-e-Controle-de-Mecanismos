# Artefatos para acoplamento CAD via MCP (Capítulo 8 e Apêndice B)

Arquivos de referência para conectar o agente OpenCode ao servidor
`autodesk-fusion-mcp` (v1.6.0) dentro do Autodesk Fusion, conforme o
Capítulo 8 (*Do texto ao CAD: agentes de IA acoplados ao Fusion 360 via MCP*) e
o Apêndice B (*Contrato de engenharia para modelagem CAD*).

## Conteúdo

- `opencode.json` — configuração declarativa do cliente OpenCode apontando para
  o servidor MCP local (`http://127.0.0.1:8765/mcp`, Listagem 8.2).
- `AGENTS.md` — contrato completo de engenharia com conversão obrigatória de
  unidades, introspecção da API, boas práticas B-Rep, validação visual e limites
  de atuação (Listagem B.1).
- `extrair_inercia_mjcf.py` — rotina em `adsk.fusion` para converter massa (kg),
  centro de massa (cm -> m) e momentos principais de inércia (kg·cm² -> kg·m²)
  em elementos `<inertial>` do formato MJCF/MuJoCo (Listagem 8.5).

## Uso rápido

1. Instale e ative o complemento `AutodeskFusionMCP` (v1.6.0) no Autodesk Fusion
   e confirme em `http://127.0.0.1:8765/health` que o servidor responde.
2. Copie `opencode.json` e `AGENTS.md` para a raiz da pasta do seu projeto CAD.
3. Abra a pasta no OpenCode, verifique a conexão com `/mcps` e envie o
   enunciado de modelagem em linguagem natural.
4. Para gerar tags `<inertial>` do modelo ativo no Fusion 360 para simulação no
   MuJoCo, execute `extrair_inercia_mjcf.py` dentro da sessão do CAD (via
   `execute_python` ou em *Utilitários -> Scripts e Complementos*).
