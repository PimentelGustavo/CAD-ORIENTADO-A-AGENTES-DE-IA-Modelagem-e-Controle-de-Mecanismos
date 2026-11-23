# Guia prático de instalação e configuração (CAD–MCP)

Este guia espelha o **Apêndice E** do livro *CAD Orientado a Agentes de IA:
Modelagem e Controle de Mecanismos*, concentrando os passos dependentes de
sistema operacional, versões e menus de interface.

## Ambiente de referência testado (novembro de 2026)

| Componente | Configuração e versão verificadas |
|---|---|
| Sistema operacional | Windows 11 (sem Git e sem Python externo), com caminho equivalente no macOS |
| Sistema CAD | Autodesk Fusion 360 (licença educacional, espaço de trabalho **Projeto**) |
| Servidor MCP | `autodesk-fusion-mcp` v1.6.0 (`http://127.0.0.1:8765/mcp`) |
| Cliente de agente | OpenCode Desktop (`opencode.json` com `mcp.<nome>.enabled`) |

> Versões mais recentes do Fusion, do servidor MCP ou do cliente OpenCode podem
> alterar caminhos de menu ou o esquema JSON de configuração. Confirme sempre na
> documentação vigente de cada ferramenta.

---

## Passo 1 — Download do pacote oficial

1. Acesse a página de versões de `autodesk-fusion-mcp`:
   <https://github.com/frankhommers/autodesk-fusion-mcp/releases>.
2. Baixe `AutodeskFusionMCP-v1.6.0.zip` na seção *Assets* (aprox. 100 KB).
3. Confirme o arquivo na pasta *Downloads*.

**Resultado esperado:** `AutodeskFusionMCP-v1.6.0.zip` disponível em *Downloads*.

## Passo 2 — Extração na pasta nativa de complementos

O Windows 11 oculta extensões conhecidas por padrão; antes de criar os arquivos
`.json` e `.md` na pasta do projeto, ative **Visualizar -> Mostrar -> Extensões
de nomes de arquivos** no Explorador (`Win+E`) para evitar arquivos com dupla
extensão (`opencode.json.txt`).

1. Extraia `AutodeskFusionMCP-v1.6.0.zip`.
2. No Explorador de Arquivos, navegue até:
   - **Windows:** `%APPDATA%\Autodesk\Autodesk Fusion 360\API\AddIns`
   - **macOS:** `~/Library/Application Support/Autodesk/Autodesk Fusion 360/API/AddIns`
3. Mova a pasta para dentro de `AddIns` garantindo exatamente a estrutura abaixo
   (sem pasta intermediária duplicada):

```text
AddIns/
  AutodeskFusionMCP/
    AutodeskFusionMCP.py
    AutodeskFusionMCP.manifest
```

**Resultado esperado:** os arquivos `.py` e `.manifest` estão diretamente dentro
de `AddIns/AutodeskFusionMCP/`.

## Passo 3 — Ativação do servidor no Autodesk Fusion

1. Inicie o Fusion e abra ou crie um documento de modelagem (*Sem título*),
   confirmando que o espaço de trabalho ativo é **Projeto**.
2. Acesse **Utilitários -> Complementos -> Scripts e complementos** (`Shift+S`).
3. Na aba **Complementos** (*Meus complementos*), selecione `AutodeskFusionMCP`,
   marque **Executar na inicialização** e clique em **Executar**.
4. No navegador, acesse `http://127.0.0.1:8765/health` e confirme a resposta JSON
   de estado (`status`).

**Resultado esperado:** painel exibindo `v1.6.0`, `127.0.0.1:8765/mcp` e estado
operacional, com retorno JSON válido em `/health`.

## Passo 4 — Configuração da pasta do projeto (`opencode.json` + `AGENTS.md`)

1. Crie uma pasta dedicada para o projeto (por exemplo, `Projeto Padrao`).
2. Copie para a raiz dessa pasta os arquivos `opencode.json` e `AGENTS.md`
   disponíveis neste diretório (`cad-mcp/`).
   - Para aplicar globalmente no OpenCode, salve `opencode.json` em
     `%USERPROFILE%\.config\opencode` (ou utilize `opencode mcp add`).
   - Clientes ou versões que adotam o esquema alternativo agrupam servidores em
     `mcp.servers` com `disabled: true`; valide contra `$schema` e confira com
     `opencode mcp list`.

**Resultado esperado:** exatamente `opencode.json` e `AGENTS.md` na raiz do
projeto, com JSON válido e porta igual à exibida no painel do Fusion.

## Verificação inicial da sessão

Com o Fusion aberto à esquerda e o OpenCode à direita na pasta do projeto, execute:

```text
> /mcps
  autodesk-fusion   connected
```

Com a conexão confirmada, siga o enunciado e os critérios de verificação
descritos no Capítulo 8 do livro.
