# Análise Bioinformática da Via de Degradação da Atrazina em *Pseudomonas* sp. ADP

Projeto prático da unidade curricular de **Laboratórios de Bioinformática (2026/2027)** focado na caracterização dos genes catabólicos da atrazina presentes no plasmídeo **pADP-1** (`U66917.2` / `NC_004956.1`).

## Elementos do Grupo e Genes Atribuídos

| Elemento | Gene | Enzima | Protein ID (`U66917.2`) |
| :--- | :---: | :--- | :---: |
| Diogo Brito | `atzA` | Atrazina clorohidrolase | `AAK50270.1` |
| David Fernandes | `atzB` | Hidroxiatrazina etilaminohidrolase | `AAC45138.1` |
| Bruno Martins | `atzC` | *N*-isopropilamelida isopropilaminohidrolase | `AAB96621.1` |
| Jakes Peñagarikano | `atzD` | Ácido cianúrico amidohidrolase | `AAK50331.1` |

## Estrutura do Repositório

* `data/raw/`: Registos GenBank (`.gb`) descarregados do NCBI em *cache*.
* `data/fasta/`: Sequências nucleotídicas (CDS) e proteicas extraídas em formato FASTA.
* `src/`: Módulo Python (`Pseudomonas_genes_analisys.py`) com as funções reutilizáveis do pipeline.
* `notebooks/`: Jupyter Notebooks organizados por etapa de análise (`01_gene_selection.ipynb`, etc.).

## Instalação e Execução

```bash
pip install -r requirements.txt