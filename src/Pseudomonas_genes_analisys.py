from collections import Counter
import os
import shutil
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import py3Dmol
import Bio
from Bio import AlignIO, Blast, Entrez, ExPASy, Phylo, SeqIO, SwissProt
from Bio.PDB import NeighborSearch, PDBList, PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

def search_ncbi_records(email, query, db="nuccore", retmax=20):
    """
    Pesquisa registos numa base de dados do NCBI e devolve uma lista com os Accession IDs.

    Argumentos:
        email (str): Endereço de e-mail para identificação junto do NCBI.
        query (str): Expressão de pesquisa a utilizar no Entrez.
        db (str): Base de dados do NCBI a pesquisar (por defeito: "nuccore").
        retmax (int): Número máximo de registos a devolver (por defeito: 20).

    Exemplo:
        registos = search_ncbi_records("aluno@uminho.pt", '"Pseudomonas sp. ADP"[Organism]')
    """

    Entrez.email = str(email)
    search_handle = Entrez.esearch(db=db, term=query, retmax=retmax)
    search_results = Entrez.read(search_handle)
    search_handle.close()

    id_list = search_results["IdList"]
    if not id_list:
        print("Nenhum registo encontrado.")
        return []

    summary_handle = Entrez.esummary(db=db, id=",".join(id_list))
    summaries = Entrez.read(summary_handle)
    summary_handle.close()

    print(f"Encontrados {len(summaries)} registos para '{query}':")
    for doc in summaries:
        print(
            f"  - Accession: {doc['AccessionVersion']} | "
            f"Tamanho: {int(doc['Length'])} bp | "
            f"Atualizado em: {doc['UpdateDate']} | "
            f"Título: {doc['Title']}"
        )
    return [i["AccessionVersion"] for i in summaries]

def fetch_genbank_record(email, seq_id, organism, output_dir="../data/raw"):

    """
    Descarrega um registo do NCBI em formato GenBank (.gb) e guarda-o localmente.

    Argumentos:
        email (str): Endereço de e-mail para identificação junto do NCBI.
        seq_id (str): Accession ID do registo a descarregar (ex.: "U66917.2").
        organism (str): Nome do organismo usado para nomear o ficheiro guardado.
        output_dir (str): Pasta onde o ficheiro .gb será guardado (por defeito: "../data/raw").

    Exemplo:
        ficheiro = fetch_genbank_record("aluno@uminho.pt", "U66917.2", "Pseudomonas sp. ADP")
    """
   
    os.makedirs(output_dir, exist_ok=True)
    Entrez.email = str(email)
    org_clean = "_".join(organism.split(" "))
    gb_filename = os.path.join(output_dir, f"{seq_id}_{org_clean}.gb")

    if not os.path.exists(gb_filename):
        print(f"DOWNLOADING RECORDS {seq_id}, {org_clean}")
        stream = Entrez.efetch(db="nuccore", id=seq_id, rettype="gbwithparts", retmode="text")
        with open(gb_filename, "w") as file_gb:
            file_gb.write(stream.read())
        stream.close()
        print(f"DOWNLOAD OF FILE: {gb_filename} COMPLETE.")
    else:
        print(f"FILE ALREADY DOWNLOADED: {gb_filename}")

    return gb_filename

def extract_genes_from_genbank(file, genes, output_dir="../data/fasta"):

    """
    Extrai as sequências de DNA (CDS) e proteína dos genes indicados para ficheiros FASTA.

    Argumentos:
        file (str): Caminho para o ficheiro GenBank (.gb) local.
        genes (list[str]): Lista com os nomes dos genes a extrair (ex.: ["atzA", "atzB"]).
        output_dir (str): Pasta onde os ficheiros .fasta serão guardados (por defeito: "../data/fasta").

    Exemplo:
        extract_genes_from_genbank("../data/raw/U66917.2_Pseudomonas_sp._ADP.gb", ["atzA", "atzB"])
    """
    
    os.makedirs(output_dir, exist_ok=True)
    record = SeqIO.read(file, "genbank")
    print(record.id, record.description)

    organism = record.annotations["organism"]
    organism_without_spaces = "_".join(organism.split(" "))

    for gene in genes:
        dna_file = os.path.join(output_dir, f"{gene}_DNA_{organism_without_spaces}.fasta")
        prot_file = os.path.join(output_dir, f"{gene}_protein_{organism_without_spaces}.fasta") 

        if not os.path.exists(dna_file) or not os.path.exists(prot_file):
            print(f"EXTRACTING FASTA FILES FOR GENE: {gene.upper()}")
            for feature in record.features:
                if feature.type == "CDS":
                    gene_name = feature.qualifiers.get("gene", [""])[0]
                    if gene == gene_name:
                        protein_id = feature.qualifiers.get("protein_id", [""])[0]
                        product = feature.qualifiers.get("product", [""])[0]
                        translation = feature.qualifiers.get("translation", [""])[0]
                        cds_seq = feature.extract(record.seq)

                        cds_record = Bio.SeqRecord.SeqRecord(
                            cds_seq,
                            id=f"{gene_name}_{organism_without_spaces}",
                            description=f"{product} [{organism}] location={feature.location}"
                        )
                        SeqIO.write(cds_record, dna_file, "fasta")
                        print(f"SAVED FASTA OF DNA SEQ OF GENE: {gene.upper()}")

                        if translation:
                            prot_record = Bio.SeqRecord.SeqRecord(
                                Seq(translation),
                                id=protein_id,
                                description=f"{gene_name} - {product} [{organism}]"
                            )
                            SeqIO.write(prot_record, prot_file, "fasta")
                            print(f"SAVED FASTA OF PROTEIN SEQ OF GENE: {gene.upper()}")
        else:
            print(f"PROTEIN AND DNA FILES OF {gene.upper()} ALREADY EXTRACTED")

def analyze_genomic_context(file, target_genes, window_size=4, output_dir="../data/raw"):

    """
    Mostra a informação da estirpe/plasmídeo e os genes vizinhos a montante e a jusante de cada gene alvo.

    Argumentos:
        file (str): Caminho para o ficheiro GenBank (.gb) local.
        target_genes (list[str]): Lista com os nomes dos genes a analisar (ex.: ["atzA", "atzB"]).
        window_size (int): Número de genes vizinhos a mostrar antes e depois de cada gene alvo (por defeito: 4).

    Exemplo:
        analyze_genomic_context("U66917.2_Pseudomonas_sp._ADP.gb", ["atzA", "atzD"], window_size=4)
    """
    filepath = file if os.path.exists(file) else os.path.join(output_dir, file)
    record = SeqIO.read(filepath, "genbank")

    for feature in record.features:
        if feature.type == "source":
            plasmid = feature.qualifiers.get("plasmid", ["N/A"])[0]
            strain  = feature.qualifiers.get("strain",  ["N/A"])[0]
            print(f"STRAIN: {strain} \nPLASMID: {plasmid}\n")
            break

    all_cds = [f for f in record.features if f.type == "CDS"]

    for index, feature in enumerate(all_cds):
        gene_name = feature.qualifiers.get("gene", [""])[0]

        if gene_name in target_genes:
            protein_id = feature.qualifiers.get("protein_id", ["N/A"])[0]
            db_xref    = feature.qualifiers.get("db_xref", [])
            print(f"{gene_name} | Protein ID: {protein_id} | db_xref: {db_xref}")

            start = max(0, index - window_size)
            end   = min(len(all_cds), index + window_size + 1)

            for i in range(start, end):
                viz    = all_cds[i]
                v_gene = viz.qualifiers.get("gene", ["N/A"])[0]
                v_prod = viz.qualifiers.get("product", ["N/A"])[0]
                v_loc  = viz.location
                marker = "[TARGET GENE]" if i == index else "[NEIGHBOUR]"
                print(f"{marker:<13s} CDS #{i+1}: {v_gene} | {v_prod} | {v_loc}")
            print("\n")


def blast_or_load(xml_file, program=None, database=None, query=None, **kwargs):
    """
    Devolve um registo BLAST já lido, correndo a pesquisa no NCBI apenas se o ficheiro XML ainda não existir.

    Argumentos:
        xml_file (str): Caminho onde o ficheiro XML será guardado ou lido.
        program (str): Programa BLAST a utilizar (ex.: "blastp", "blastn").
        database (str): Base de dados alvo no NCBI (ex.: "swissprot", "nr").
        query (str): Sequência de pesquisa em formato FASTA ou texto.
        **kwargs: Parâmetros extra opcionais aceites pelo Blast.qblast (ex.: hitlist_size=50).

    Exemplo:
        blast_rec = blast_or_load("../data/blast/atzA_swissprot.xml", program="blastp", database="swissprot", query=seq_fasta)
    """
    if os.path.dirname(xml_file):
        os.makedirs(os.path.dirname(xml_file), exist_ok=True)

    if not os.path.exists(xml_file):
        print(f"running {program} against {database} ... (this can take minutes)")
        stream = Blast.qblast(program, database, query, **kwargs)
        with open(xml_file, "wb") as out:          # note: binary mode
            out.write(stream.read())
        stream.close()
        print("saved", xml_file)
    else:
        print("reusing", xml_file)
    return Blast.read(xml_file)


def blast_to_dataframe(blast_record, evalue_thresh=1e-10, cov_thresh=80.0, critical_positions=None):
    """
    Converte os hits que cumprem E-value e cobertura mínimos numa tabela pandas.
    Opcionalmente inspeciona resíduos em posições específicas da query (1-based).
    """
    query_len = len(blast_record.query.seq)
    rows = []

    for hit in blast_record:
        best_hsp = hit[0]
        evalue = best_hsp.annotations["evalue"]

        # coordinates[1] corresponde à query; o fim é exclusivo
        q_start, q_end = best_hsp.coordinates[1][0], best_hsp.coordinates[1][-1]
        query_cov = 100 * (q_end - q_start) / query_len

        if evalue <= evalue_thresh and query_cov >= cov_thresh:
            identity_pct = 100 * best_hsp.annotations["identity"] / best_hsp.length
            positives_pct = 100 * best_hsp.annotations["positive"] / best_hsp.length
            
            row = {
                "accession": hit.target.name,
                "description": hit.target.description[:75],
                "subject_len": len(hit.target.seq),
                "bit_score": round(best_hsp.annotations["bit score"], 1),
                "evalue": evalue,
                "identity_%": round(identity_pct, 1),
                "positives_%": round(positives_pct, 1),
                "query_cov_%": round(query_cov, 1),
                "aln_len": best_hsp.length,
            }

            if critical_positions:
                indices_query = list(best_hsp.indices[1])
                for pos in critical_positions:
                    idx_py = pos - 1  # converter 1-based para 0-based
                    if idx_py in indices_query:
                        col = indices_query.index(idx_py)
                        row[f"pos_{pos}"] = best_hsp[0][col]
                    else:
                        row[f"pos_{pos}"] = "-"

            rows.append(row)

    return pd.DataFrame(rows)


def analyze_swissprot_record(uniprot_id, gene_name, output_dir="../data/raw", expected_residues=None):
    """
    Descarrega (com cache) e analisa um registo curado do Swiss-Prot.
    Extrai função, cofatores, cinética, localização, referências cruzadas e valida resíduos-chave.

    Argumentos:
        uniprot_id (str): ID de acesso UniProt/Swiss-Prot (ex.: "P72156").
        gene_name (str): Nome do gene (ex.: "atzA").
        output_dir (str): Pasta onde o ficheiro .txt será guardado (por defeito: "../data/raw").
        expected_residues (dict, opcional): Dicionário {posicao_1based: "AA"} para validar na sequência.
    """
    os.makedirs(output_dir, exist_ok=True)
    txt_file = os.path.join(output_dir, f"{uniprot_id}_{gene_name}.txt")

    if not os.path.exists(txt_file):
        print(f"A descarregar registo Swiss-Prot {uniprot_id} ({gene_name})...")
        with ExPASy.get_sprot_raw(uniprot_id) as handle:
            with open(txt_file, "w") as out:
                out.write(handle.read())
    else:
        print(f"A reutilizar ficheiro local: {txt_file}")

    with open(txt_file) as handle:
        record = SwissProt.read(handle)

    print(f"\n=== {gene_name.upper()} | {record.entry_name} ({uniprot_id}) | {record.sequence_length} aa ===")
    print(f"Descrição: {record.description}")

    # 1. Comentários funcionais exigidos no guião (cofator, cinética, atividade, localização)
    tags_interesse = (
        "CATALYTIC ACTIVITY",
        "COFACTOR",
        "BIOPHYSICOCHEMICAL PROPERTIES",
        "SUBCELLULAR LOCATION",
        "FUNCTION",
    )
    print("\n--- Propriedades Bioquímicas e Localização ---")
    for comment in record.comments:
        if comment.startswith(tags_interesse):
            print(f"  * {comment}")

    # 2. Referências cruzadas úteis para o Passo 3 e Tabela da Turma (InterPro, Pfam, PDB, AlphaFold)
    print("\n--- Bases de Dados Cruzadas (Domínios e Estrutura 3D) ---")
    for xref in record.cross_references:
        if xref[0] in ("InterPro", "Pfam", "PDB", "AlphaFoldDB"):
            print(f"  * {xref[0]}: {' | '.join(xref[1:])}")

    # 3. Sítios ativos e ligandos metálicos anotados no próprio Swiss-Prot
    print("\n--- Sítios Ativos / Ligação a Metais (Anotação UniProt) ---")
    for feat in record.features:
        if feat.type in ("ACT_SITE", "BINDING", "METAL"):
            desc = feat.qualifiers.get("note", feat.qualifiers.get("ligand", ""))
            print(f"  * {feat.type} {feat.location}: {desc}")

    # 4. Validação explícita de resíduos-chave na sequência (se fornecidos)
    if expected_residues:
        print("\n--- Validação de Resíduos Críticos na Sequência ---")
        for pos, aa_esperado in expected_residues.items():
            aa_real = record.sequence[pos - 1]
            estado = "OK" if aa_real == aa_esperado else f"DIFERENTE (esperado {aa_esperado})"
            print(f"  * Posição {pos}: {aa_real} -> {estado}")

    # 5. Referências bibliográficas experimentais
    print(f"\n--- Referências Experimentais no Registo ({len(record.references)}) ---")
    for ref in record.references[:3]:
        print(f"  * {ref.authors} ({ref.location}) - {ref.title}")

    return record


def analyze_structure(
    pdb_source,
    chain_id="A",
    catalytic_residues=None,
    specificity_residues=None,
    distance_pairs=None,
    is_alphafold=False,
    pdb_dir="../data/pdb",
    pocket_radius=5.0,
):
    """Função genérica para análise estrutural (Bio.PDB) para todos os genes do grupo.

    Parâmetros:
    - pdb_source: código PDB de 4 letras (ex: "4V1X") OU caminho para ficheiro local (ex: "../data/pdb/AF_atzB.pdb")
    - chain_id: letra da cadeia proteica a analisar (ex: "A")
    - catalytic_residues: dict {posição: "RES"} dos resíduos catalíticos / coordenação de metal
    - specificity_residues: dict {posição: "RES"} dos resíduos do bolso / especificidade
    - distance_pairs: lista de tuplos [(pos1, "ATOM1", pos2, "ATOM2"), ...] para medir distâncias entre resíduos
    - is_alphafold: True se for um modelo previsto (calcula pLDDT a partir do B-factor)
    - pdb_dir: pasta para guardar ficheiros descarregados do PDB
    - pocket_radius: raio em Angstroms (4.0 a 5.0) para identificar o bolso em torno de ligandos
    """
    catalytic_residues = catalytic_residues or {}
    specificity_residues = specificity_residues or {}
    distance_pairs = distance_pairs or []

    print("============================================================")
    print(f" ANÁLISE ESTRUTURAL: {pdb_source} (Cadeia {chain_id})")
    print("============================================================\n")

    if os.path.isfile(pdb_source):
        ficheiro_pdb = pdb_source
        nome_estrutura = os.path.basename(pdb_source).split(".")[0]
    else:
        os.makedirs(pdb_dir, exist_ok=True)
        pdbl = PDBList()
        ficheiro_pdb = pdbl.retrieve_pdb_file(
            pdb_source, pdir=pdb_dir, file_format="pdb"
        )
        nome_estrutura = pdb_source

    parser = PDBParser(QUIET=True)
    estrutura = parser.get_structure(nome_estrutura, ficheiro_pdb)
    cadeia = estrutura[0][chain_id]


    print("--- 1. Validação dos Resíduos Críticos ---")
    todos_criticos = {**catalytic_residues, **specificity_residues}

    for pos, esperado in todos_criticos.items():
        if pos in cadeia:
            encontrado = cadeia[pos].resname
            estado = (
                "OK" if encontrado == esperado else f"DIFERENTE ({encontrado})"
            )
            print(
                f"  * Posição {pos:>3}: esperado {esperado} | encontrado {encontrado} -> {estado}"
            )
        else:
            print(f"  * Posição {pos:>3}: NÃO ENCONTRADA na cadeia {chain_id}")


    print("\n--- 2. Distâncias Interatómicas no Sítio Catalítico ---")

    # Verificar se existe algum metal (Fe, Zn, Mn, Co, etc.) e medir coordenação
    atomo_metal = None
    for residuo in cadeia:
        if residuo.id[0] not in [" ", "W"]:
            for atomo in residuo:
                if atomo.element in ["FE", "ZN", "MN", "CO", "MG", "CU"]:
                    atomo_metal = atomo
                    break

    if atomo_metal is not None:
        print(f"  * Cofator metálico detetado: {atomo_metal.name}")
        atomos_coord = ["NE2", "ND1", "OD1", "OD2", "OE1", "OE2", "SG"]
        for pos in catalytic_residues:
            if pos in cadeia:
                res = cadeia[pos]
                dists = {
                    a: res[a] - atomo_metal for a in atomos_coord if a in res
                }
                if dists:
                    melhor_atomo = min(dists, key=dists.get)
                    print(
                        f"    - {res.resname}{pos} ({melhor_atomo}) <---> {atomo_metal.name}: {dists[melhor_atomo]:.2f} Å"
                    )


    print(f"\n--- 3. Bolso de Ligação (Resíduos a <= {pocket_radius} Å) ---")
   
    atomos_proteina = [
        atomo for res in cadeia if res.id[0] == " " for atomo in res
    ]
    ns = NeighborSearch(atomos_proteina)

    ligandos = [
        res for res in cadeia if res.id[0] not in [" ", "W"] and len(res) > 1
    ]

    if ligandos:
        for lig in ligandos:
            vizinhos = set()
            for atomo in lig:
                vizinhos.update(
                    ns.search(atomo.get_coord(), radius=pocket_radius, level="R")
                )
            ordenados = sorted(vizinhos, key=lambda r: r.id[1])
            nomes = [f"{r.resname}{r.id[1]}" for r in ordenados]
            print(
                f"  * Ligando {lig.resname} (pos {lig.id[1]}): {', '.join(nomes)}"
            )
    else:
        print(
            "  * Sem ligandos orgânicos na cadeia (apenas iões/água ou modelo previsto)."
        )


    print("\n--- 4. Exposição ao Solvente (SASA) e Métricas por Resíduo ---")
    sr = ShrakeRupley()
    sr.compute(estrutura, level="R")

    tabela = []
    for pos in sorted(todos_criticos.keys()):
        if pos in cadeia:
            res = cadeia[pos]
            papel = (
                "Catalítico"
                if pos in catalytic_residues
                else "Especificidade / Bolso"
            )
            linha = {
                "Posição": pos,
                "Resíduo": res.resname,
                "Função": papel,
                "SASA (Å²)": round(res.sasa, 2),
            }

    return pd.DataFrame(tabela)

def analyze_mutations_structure(
    pdb_file,
    mutations_dict,
    chain_id="A",
    metal_element="FE",
    pocket_cutoff=12.0,
):
    """
    Analisa a distância ao metal catalítico e a exposição ao solvente (SASA)
    para um conjunto de posições mutacionais numa estrutura PDB.
    """
    pdb_path = os.fspath(pdb_file)
    structure_id = os.path.splitext(os.path.basename(pdb_path))[0].upper()

    parser = PDBParser(QUIET=True)
    estrutura = parser.get_structure(structure_id, pdb_path)
    cadeia = estrutura[0][chain_id]

    # Calcular SASA para toda a estrutura
    sr = ShrakeRupley()
    sr.compute(estrutura, level="R")

    # Localizar o átomo metálico no centro ativo
    metais = [
        atomo
        for res in cadeia
        if res.id[0] not in [" ", "W"]
        for atomo in res
        if atomo.element == metal_element.upper()
    ]
    if not metais:
        raise ValueError(f"Metal '{metal_element}' não encontrado na cadeia {chain_id}.")
    metal = metais[0]

    dados_mut = []
    for pos, desc in mutations_dict.items():
        if pos not in cadeia:
            continue
        res = cadeia[pos]
        dist_metal = res["CA"] - metal  # Distância do Carbono Alfa ao metal
        regiao = (
            f"Dentro do bolso ativo (< {pocket_cutoff} Å)"
            if dist_metal < pocket_cutoff
            else f"Fora do sítio ativo (> {pocket_cutoff} Å)"
        )
        dados_mut.append({
            "Posição": f"{res.resname}{pos}",
            "Mutação / Papel": desc,
            f"Distância ao {metal_element} (Å)": round(float(dist_metal), 2),
            "SASA (Å²)": round(float(res.sasa), 2),
            "Localização Estrutural": regiao,
        })

    return pd.DataFrame(dados_mut)

def visualize_structure(
    pdb_file,
    chain_id="A",
    catalytic_labels=None,
    pocket_labels=None,
    mutation_labels=None,
    metal_elements=None,
    ligand_resnames=None,
    save_html=None,
    width=850,
    height=600,
):
    """Gera uma visualização 3D interativa (py3Dmol) padronizada para o portefólio do grupo.

    Parâmetros:
    - pdb_file: caminho para o ficheiro .pdb ou .ent (ex: "../data/pdb/pdb4v1x.ent")
    - chain_id: cadeia a mostrar (ex: "A")
    - catalytic_labels: dict {posição: "Etiqueta"} -> pintados a LARANJA
    - pocket_labels: dict {posição: "Etiqueta"} -> pintados a VERDE
    - mutation_labels: dict {posição: "Etiqueta"} -> pintados a AZUL
    - metal_elements: lista de metais a destacar a VERMELHO (ex: ["FE", "ZN"])
    - ligand_resnames: lista de ligandos orgânicos a destacar a ROXO (ex: ["HEMT"])
    - save_html: caminho opcional para gravar HTML interativo para o Padlet
    """
    catalytic_labels = catalytic_labels or {}
    pocket_labels = pocket_labels or {}
    mutation_labels = mutation_labels or {}
    metal_elements = metal_elements or []
    ligand_resnames = ligand_resnames or []

    with open(pdb_file, "r", encoding="utf-8") as f:
        pdb_data = f.read()

    view = py3Dmol.view(width=width, height=height)
    view.addModel(pdb_data, "pdb")

    # 1. Base: apenas a cadeia escolhida em Cartoon cinzento + Superfície transparente
    view.setStyle({}, {})
    view.setStyle(
        {"chain": chain_id, "hetflag": False}, {"cartoon": {"color": "lightgray"}}
    )
    view.addSurface(
        py3Dmol.VDW,
        {"opacity": 0.25, "color": "white"},
        {"chain": chain_id, "hetflag": False},
    )

    # 2. Cofatores metálicos (Esfera Vermelha)
    for metal in metal_elements:
        sel_metal = {"chain": chain_id, "elem": metal}
        view.setStyle(sel_metal, {"sphere": {"color": "red", "radius": 1.2}})
        view.addLabel(
            metal,
            {"backgroundColor": "red", "fontColor": "white"},
            sel_metal,
        )

    # 3. Ligandos orgânicos (Sticks Roxos) - útil se algum colega tiver substrato no PDB
    for resn in ligand_resnames:
        sel = {"chain": chain_id, "resn": resn}
        view.setStyle(sel, {"stick": {"color": "purple", "radius": 0.3}})
        view.addLabel(
            resn,
            {"backgroundColor": "purple", "fontColor": "white", "fontSize": 12},
            sel,
        )

    # 4. Função auxiliar interna para pintar e etiquetar grupos de resíduos
    grupos = [
        (catalytic_labels, "orange", "black"),
        (pocket_labels, "green", "white"),
        (mutation_labels, "dodgerblue", "white"),
    ]

    for dicionario, cor_fundo, cor_texto in grupos:
        for pos, etiqueta in dicionario.items():
            sel = {"chain": chain_id, "resi": pos}
            view.addStyle(sel, {"stick": {"color": cor_fundo, "radius": 0.25}})
            view.addLabel(
                etiqueta,
                {
                    "backgroundColor": cor_fundo,
                    "fontColor": cor_texto,
                    "fontSize": 11,
                    "backgroundOpacity": 0.85,
                },
                sel,
            )

    view.zoomTo({"chain": chain_id})

    if save_html:
        parent_dir = os.path.dirname(os.fspath(save_html))
        if parent_dir:
            os.makedirs(parent_dir, exist_ok=True)
        view.write_html(os.fspath(save_html))

    return view

def fetch_msa_sequences(email, accession_list, gene_name, output_dir=os.path.join("..", "data", "msa")):
    """
    Descarrega sequências proteicas do NCBI (com cache) e limpa os cabeçalhos
    para ficarem prontos para o alinhamento múltiplo (MSA) e árvore filogenética.
    """
    os.makedirs(output_dir, exist_ok=True)
    output_file = os.path.join(output_dir, f"{gene_name}_SEQS_FOR_MSA.fasta")

    Entrez.email = str(email)

    if not os.path.exists(output_file):
        print(f"A descarregar {len(accession_list)} sequências para o MSA de {gene_name}...")
        registos_limpos = []

        for acc in accession_list:
            handle = Entrez.efetch(db="protein", id=acc, rettype="gp", retmode="text")
            record = SeqIO.read(handle, "genbank")
            handle.close()

            org = record.annotations.get("organism", "Desconhecido").replace(" ", "_")
            record.id = f"{acc}_{org}"
            record.description = ""

            registos_limpos.append(record)
    

        with open(output_file, "w", encoding="utf-8") as out_handle:
            SeqIO.write(registos_limpos, out_handle, "fasta")
        print(f"Ficheiro guardado com sucesso: {output_file}")
    else:
        print(f"A reutilizar ficheiro já existente: {output_file}")

    return output_file



def run_msa_mafft(
    input_fasta,
    output_filename="atzA_alinhado.fasta",
    output_dir=os.path.join("..", "data", "msa"),
    mafft_path=r"C:\tools\mafft\mafft.bat",
):
    """
    Executa o alinhamento múltiplo de sequências (MSA) usando o MAFFT (com cache).
    Compatível com instalações manuais (C:\\tools\\mafft\\mafft.bat), Conda, Windows, macOS e Linux.
    """
    os.makedirs(output_dir, exist_ok=True)
    output_file = os.path.join(output_dir, output_filename)

    if os.path.exists(output_file):
        print(f"A reutilizar alinhamento em cache: {output_file}")
        return output_file

    exe_mafft = mafft_path if os.path.exists(mafft_path) else shutil.which("mafft")

    with open(output_file, "w", encoding="utf-8") as out_handle:
        subprocess.run([exe_mafft, "--auto", input_fasta], stdout=out_handle, stderr=subprocess.PIPE, text=True, check=True)

    return output_file

def plot_conservation_profile(
    alignment_file,
    gene_name,
    target_residues=None,
    output_dir=os.path.join("..", "data", "msa"),
):
    """Calcula o consenso, gera o gráfico de conservação e destaca os resíduos alvo."""
    if target_residues is None:
        target_residues = {84: "F84", 328: "N328", 331: "S331"}

    os.makedirs(output_dir, exist_ok=True)
    img_file = os.path.join(output_dir, f"{gene_name}_conservacao.png")

    aln = AlignIO.read(alignment_file, "fasta")
    n = len(aln)
    consensus, conservation = "", []

    # 1. Cálculo por coluna (Slide 32)
    for j in range(aln.get_alignment_length()):
        residues = [c for c in aln[:, j] if c != "-"]
        res, k = Counter(residues).most_common(1)[0]
        conservation.append(k / n)
        consensus += res if k / n >= 0.5 else "x"

    # 2. Localizar as colunas dos resíduos alvo na 1.ª sequência
    colunas_vermelhas = {}
    pos = 0
    for j, aa in enumerate(str(aln[0].seq)):
        if aa != "-":
            pos += 1
            if pos in target_residues:
                colunas_vermelhas[j + 1] = target_residues[pos]

    # 3. Desenhar e guardar o gráfico
    cols = range(1, len(conservation) + 1)
    cores = ["#d9383a" if c in colunas_vermelhas else "#2c6b63" for c in cols]

    fig, ax = plt.subplots(figsize=(10, 4))
    ax.bar(cols, conservation, color=cores, width=0.85)

    for col, nome in colunas_vermelhas.items():
        ax.text(col, conservation[col - 1] + 0.03, nome, color="#d9383a",
                ha="center", fontweight="bold", fontsize=9)

    ax.set_title("Fraction of the column taken by the most frequent residue", fontsize=12, pad=15)
    ax.set_xlabel("alignment column", fontsize=11, color="#555555")
    ax.set_ylim(0, 1.12)
    ax.set_xlim(0.5, len(conservation) + 0.5)
    ax.set_yticks([i / 10 for i in range(11)])
    ax.yaxis.grid(True, linestyle="-", alpha=0.25)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()
    plt.savefig(img_file, dpi=300)
    plt.close(fig)

    return consensus, img_file


def build_phylogenetic_tree(
    alignment_file,
    gene_name,
    output_dir=os.path.join("..", "data", "msa"),
):
    """Infere (NJ + BLOSUM62), enraíza no ponto médio e guarda a árvore filogenética."""
    os.makedirs(output_dir, exist_ok=True)
    tree_file = os.path.join(output_dir, f"{gene_name}_pipe.treefile")
    img_file = os.path.join(output_dir, f"{gene_name}_pipe_tree.png")

    # 1. Inferir a árvore Neighbor-Joining (com cache)
    if not os.path.exists(tree_file):
        aln = AlignIO.read(alignment_file, "fasta")
        dm = DistanceCalculator("blosum62").get_distance(aln)
        tree_nj = DistanceTreeConstructor().nj(dm)

        for clade in tree_nj.find_clades():
            if clade.name and clade.name.startswith("Inner"):
                clade.name = ""

        Phylo.write(tree_nj, tree_file, "newick")

    # 2. Ler, enraizar no ponto médio, ordenar e desenhar
    tree = Phylo.read(tree_file, "newick")
    tree.root_at_midpoint()
    tree.ladderize()

    fig, ax = plt.subplots(figsize=(11, 6))
    Phylo.draw(tree, axes=ax, branch_labels=lambda c: None, do_show=False)
    ax.set_xlim(-0.02, 0.65)
    plt.savefig(img_file, dpi=300, bbox_inches="tight")
    plt.close(fig)

    return tree_file, img_file