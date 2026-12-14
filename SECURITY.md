# Política de segurança

## Comunicação de vulnerabilidades

Utilize o canal de contato privado indicado no [perfil do mantenedor](https://github.com/AlexgrothViro). Se a opção **Security → Report a vulnerability** estiver disponível no repositório, ela também permite um relato privado. Evite divulgar detalhes técnicos em issues públicas.

Informe a versão ou o commit, a plataforma, o impacto observado e as condições de reprodução. Remova dados pessoais, identificadores de amostras e credenciais. O prazo previsto para resposta inicial é de até 14 dias.

## Escopo

O Builder é executado localmente. O instalador utiliza a rede para obter dependências. O catálogo e as opções que solicitam referências remotas também podem efetuar downloads. A verificação das somas de integridade identifica arquivos corrompidos. Uma soma fornecida pela mesma origem do arquivo não estabelece autenticidade de forma independente.

A política abrange a instalação, o processamento de arquivos, o acesso à rede e a gravação dos resultados. Apenas a versão estável mais recente recebe correções de segurança. Para questões sobre interpretação científica, consulte as [limitações](docs/manual.md#limitações).

## English

Please report vulnerabilities privately using the contact listed on the [maintainer’s profile](https://github.com/AlexgrothViro) or GitHub’s **Report a vulnerability** option when available. Include the version, platform, impact and reproduction conditions. Remove personal information, sample identifiers and credentials. Allow up to 14 days for an initial response.

The software runs locally. The installer and remote reference retrieval require network access. Checksums detect corruption. Checksums obtained from the same source as a file cannot independently establish authenticity. Only the latest stable release receives security fixes.
