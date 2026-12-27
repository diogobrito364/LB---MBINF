# Teste de reprodutibilidade

**Teste local de reprodutibilidade (27/12/2026):** ambiente virtual novo Python 3.12.16 com dependências de `requirements_atzD.txt`, cache completa e `ALLOW_NETWORK=False`. Todas as células de código foram executadas sequencialmente num processo Python em ambiente limpo, sem erros. A execução com kernel Jupyter via nbclient não foi possível no ambiente de execução devido à restrição de sockets ZeroMQ (TCP e IPC); falta a validação cruzada em Jupyter/Desktop de um colega. Os outputs foram preservados e o notebook foi validado com nbformat.

Células de código executadas: 27; erros: 0. Não se repete BLAST; MAFFT e NJ são reutilizados a partir da cache validada por hash. Imagens experimentais PyMOL pré-renderizadas.

## Verificação cruzada com colega
Clonar o repositório, instalar as dependências e executar Kernel → Restart & Run All em Jupyter. Registar nome do revisor, ambiente e erros encontrados. Não declarar esta etapa humana concluída antes da verificação.
