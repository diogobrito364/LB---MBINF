# Análise Bioinformática da Via de Degradação da Atrazina em *Pseudomonas* sp. ADP (`pADP-1`)

Projeto desenvolvido no âmbito da unidade curricular de **Laboratórios de Bioinformática (LBINF)** — Escola de Engenharia da Universidade do Minho (EEUM). O trabalho consiste na caracterização genómica, evolutiva, funcional e estrutural dos quatro genes responsáveis pelas etapas iniciais da degradação do herbicida xenobiótico **atrazina** no plasmídeo catabólico **pADP-1** de ***Pseudomonas* sp. ADP**.

## Genes em Estudo e Equipa

| Gene | Enzima | Accession (`U66917.2`) | Autor |
| :--- | :--- | :---: | :--- |
| **`atzA`** | Atrazina clorohidrolase | `AAK50270.1` | Diogo Brito |
| **`atzB`** | Hidroxiatrazina etilaminohidrolase | `AAC45138.1` | David Fernandes |
| **`atzC`** | *N*-isopropilamelida isopropilaminohidrolase | `AAB96621.1` | Bruno Martins |
| **`atzD`** | Ácido cianúrico amidohidrolase | `AAK50331.1` | Jakes Peñagarikano |

## Estrutura do Projeto

```text
.
├── data/
│   ├── raw/                  # Registos brutos descarregados do NCBI (GenBank, etc.)
│   ├── fasta/                # Sequências nucleotídicas e proteicas em formato FASTA
│   └── msa/
│       └── <gene> /             # Sequências de entrada e alinhamentos múltiplos (MAFFT)
├── notebooks/
│   ├── 01_selecao_registos_contexto_genomico.ipynb
│   └── <gene>.ipynb            # Análise completa do gene/proteína 
├── results/
│   └── <gene>/
│       ├── figuras/          # Gráficos de conservação, árvores filogenéticas e imagens PyMOL
│       └── ...               # Outputs externos (InterProScan, SignalP 6.0, DeepTMHMM, PSORTb)
├── src/
│   └── Pseudomonas_genes_analisys.py
├── .gitignore
├── requirements.txt
└── README.md
```

## Requisitos e Instalação

Ambiente testado: **Python 3.12** e **MAFFT v7.526**.

### 1. Criar ambiente e instalar dependências Python

Recomenda-se a utilização de um ambiente dedicado com **Conda**:

```bash
conda create -n lbinf python=3.12 -y
conda activate lbinf
python -m pip install -r requirements.txt
```

### 2. Dependências Externas

* **MAFFT (`v7.526`):** necessário para o alinhamento múltiplo de sequências (função `run_msa_mafft`). Deve estar instalado no sistema e acessível no `PATH` (ex.: `conda install -c bioconda mafft`, `apt install mafft`, `brew install mafft` ou instalador oficial para Windows em `C:\tools\mafft\`).
* **PyMOL** *(opcional)*: utilizado para visualização estrutural e geração de figuras dos centros ativos.
* **Ferramentas web externas:** InterProScan, SignalP 6.0, DeepTMHMM e PSORTb (os respetivos resultados são guardados em `results/<gene>/`).
* 
## Fluxo de Análise

1. **Seleção de registos e contexto genómico:** recolha e validação cruzada dos registos do NCBI e análise da vizinhança genómica dos genes `atz`.
2. **Pesquisa de homólogos e filtragem:** execução de BLASTp contra Swiss-Prot e NR, com filtragem por `E-value`, cobertura e resíduos determinantes de especificidade 
3. **Anotação funcional e análise estrutural:** mapeamento de resíduos catalíticos e de coordenação metálica, cálculo de distâncias e acessibilidade ao solvente (SASA via `ShrakeRupley` no Biopython).
4. **Alinhamento múltiplo e filogenia:** construção do MSA com MAFFT, perfil de conservação e inferência filogenética.
