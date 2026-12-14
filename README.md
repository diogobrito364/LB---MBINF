# Análise Bioinformática da Via de Degradação da Atrazina em *Pseudomonas* sp. ADP (`pADP-1`)

Projeto desenvolvido no âmbito da unidade curricular de **Laboratórios de Bioinformática (LBINF)** — Escola de Engenharia da Universidade do Minho (EEUM). O trabalho consiste na caracterização genómica, evolutiva, funcional e estrutural dos quatro genes responsáveis pelas etapas iniciais da degradação do herbicida xenobiótico **atrazina** no plasmídeo catabólico **pADP-1** de ***Pseudomonas* sp. ADP**.

## Genes em Estudo e Equipa

| Gene | Enzima | Accession (`U66917.2`) | Autor |
| :--- | :--- | :---: | :--- |
| **`atzA`** | Atrazina clorohidrolase | `AAK50270.1` | Diogo Brito |
| **`atzB`** | Hidroxiatrazina etilaminohidrolase | `AAC45138.1` | David Fernandes |
| **`atzC`** | *N*-isopropilamelida isopropilaminohidrolase | `AAB96621.1` | Bruno Martins |
| **`atzD`** | Ácido cianúrico amidohidrolase | `AAK50331.1` | Jakes Peñagarikano |

## Estrutura do Repositório

```text
├── data/
│   ├── blast/          # Resultados BLASTp em formato XML (caching local)
│   ├── fasta/          # Sequências nucleotídicas (CDS) e proteicas extraídas
│   ├── msa/            # Alinhamentos múltiplos de sequências (MAFFT)
│   ├── pdb/            # Estruturas tridimensionais experimentais (.ent / .pdb)
│   └── raw/            # Registos completos GenBank/RefSeq (.gb)
├── notebooks/          # Jupyter Notebooks com as etapas da análise e interpretação
├── results/
│   └── figuras/        # Perfis de conservação, árvores filogenéticas e gráficos
├── src/
│   └── Pseudomonas_genes_analisys.py   # Módulo com funções reutilizáveis de análise
├── .gitignore
├── README.md
└── requirements.txt
