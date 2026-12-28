from collections import Counter
import os
import shutil
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

import Bio
from Bio import AlignIO, Blast, Entrez, ExPASy, Phylo, SeqIO, SwissProt
from Bio.PDB import NeighborSearch, PDBList, PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from pathlib import Path
from Bio.PDB import PDBList, PDBParser
from Bio.PDB.SASA import ShrakeRupley
import random
from Bio.Phylo.Consensus import bootstrap_trees, get_support



def search_ncbi_records(email, query, db="nuccore", retmax=20):
    """
    Pesquisa registos numa base de dados do NCBI através da API Entrez, apresenta
    um resumo dos resultados obtidos no terminal e devolve os respetivos Accession IDs.

    Argumentos:
        email (str): Endereço de e-mail para identificação junto dos servidores do NCBI.
        query (str): Expressão de pesquisa compatível com a sintaxe do Entrez
        db (str, opcional): Nome da base de dados do NCBI a pesquisar 
        retmax (int, opcional): Número máximo de registos a recuperar na pesquisa

    Retorna:
        list[str]: Lista de strings contendo os códigos `AccessionVersion` dos registos
            encontrados. Devolve uma lista vazia (`[]`) caso não existam resultados.

    Exemplo:
        >>> registos = search_ncbi_records(
        ...     email="aluno@uminho.pt",
        ...     query='"Pseudomonas sp. ADP"[Organism]',
        ...     db="nuccore",
        ...     retmax=5
        ... )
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

def fetch_genbank_record(email, seq_id, organism, output_dir = os.path.join("..", "data", "raw")):

    """
    Descarrega um registo do NCBI (base de dados `nuccore`) em formato GenBank
    (`.gb`) através da API Entrez e guarda-o localmente. Caso o ficheiro já exista
    no destino, ignora o download.

    Argumentos:
        email (str): Endereço de e-mail para identificação junto dos servidores do NCBI
        seq_id (str): Accession ID do registo a descarregar 
        organism (str): Nome do organismo utilizado para compor o nome do ficheiro.
        output_dir (str, opcional): Diretório onde o ficheiro `.gb` será guardado

    Retorna:
        str: Caminho completo para o ficheiro `.gb` guardado (ou já existente).

    Exemplo:
        >>> ficheiro = fetch_genbank_record(
        ...     email="aluno@uminho.pt",
        ...     seq_id="U66917.2",
        ...     organism="Pseudomonas sp. ADP"
        ...)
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

def extract_genes_from_genbank(file, genes, output_dir= os.path.join("..", "data", "fasta")):

    """
    Extrai as sequências de DNA (CDS) e proteína dos genes indicados a partir de um
    ficheiro GenBank e guarda-as em ficheiros FASTA individuais no diretório de destino.
    Caso ambos os ficheiros já existam para um gene, ignora a sua extração.

    Argumentos:
        file (str): Caminho para o ficheiro GenBank local.
        genes (list[str]): Lista com os nomes dos genes a extrair.
        output_dir (str, opcional): Diretório onde os ficheiros `.fasta` serão guardados.

    Retorna:
        None

    Exemplo:
        >>> extract_genes_from_genbank(
        ...     file="../data/raw/U66917.2_Pseudomonas_sp._ADP.gb",
        ...     genes=["atzA", "atzB"]
        ... )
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

def analyze_genomic_context(file, target_genes, window_size=4, output_dir= os.path.join("..", "data", "raw")):

    """
    Apresenta no terminal a informação da estirpe e do plasmídeo a partir de um
    ficheiro GenBank, bem como o contexto genómico dos genes alvo, listando os
    genes vizinhos a montante e a jusante dentro da janela definida.

    Argumentos:
        file (str): Nome ou caminho para o ficheiro GenBank local.
        target_genes (list[str]): Lista com os nomes dos genes alvo a analisar.
        window_size (int, opcional): Número de genes vizinhos a mostrar antes e depois de cada gene alvo.
        output_dir (str, opcional): Diretório onde o ficheiro será procurado caso não exista no caminho direto.

    Retorna:
        None

    Exemplo:
        >>> analyze_genomic_context(
        ...     file="U66917.2_Pseudomonas_sp._ADP.gb",
        ...     target_genes=["atzA", "atzD"],
        ...     window_size=4
        ... )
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
    Executa uma pesquisa BLAST no NCBI e guarda o resultado em formato XML caso
    o ficheiro ainda não exista localmente. Em qualquer dos casos, lê e devolve
    o registo BLAST a partir desse ficheiro XML.

    Argumentos:
        xml_file (str): Caminho onde o ficheiro XML será guardado ou lido.
        program (str, opcional): Programa BLAST a utilizar.
        database (str, opcional): Base de dados alvo no NCBI.
        query (str, opcional): Sequência de pesquisa em formato FASTA ou texto.
        **kwargs: Parâmetros adicionais opcionais aceites pelo `Blast.qblast`.

    Retorna:
        Bio.Blast.Record.Blast: Objeto com o registo BLAST lido do ficheiro XML.

    Exemplo:
        >>> blast_rec = blast_or_load(
        ...     xml_file="../data/blast/atzA_swissprot.xml",
        ...     program="blastp",
        ...     database="swissprot",
        ...     query=seq_fasta
        ... )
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
    Filtra os hits de um registo BLAST pelos limites máximos de E-value e mínimos
    de cobertura da query, convertendo os resultados numa tabela pandas com métricas
    de alinhamento. Opcionalmente, extrai os resíduos alinhados em posições
    específicas da query.

    Argumentos:
        blast_record (Bio.Blast.Record.Blast): Objeto com o registo BLAST a processar.
        evalue_thresh (float, opcional): Valor máximo de E-value permitido para manter o hit.
        cov_thresh (float, opcional): Percentagem mínima de cobertura da query exigida.
        critical_positions (list[int], opcional): Lista de posições da query a inspecionar.

    Retorna:
        pandas.DataFrame: Tabela com as métricas de alinhamento dos hits filtrados e,
            caso fornecido, os resíduos correspondentes às posições críticas.

    Exemplo:
        >>> df = blast_to_dataframe(
        ...     blast_record=blast_rec,
        ...     evalue_thresh=1e-10,
        ...     cov_thresh=80.0,
        ...     critical_positions=[92, 125]
        ... )
    """
     
    query_len = len(blast_record.query.seq)
    rows = []

    for hit in blast_record:
        best_hsp = hit[0]
        evalue = best_hsp.annotations["evalue"]

        # coordinates[1] corresponde à query;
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


def analyze_swissprot_record(uniprot_id, gene_name, output_dir= os.path.join("..", "data", "raw"), expected_residues=None):

    """
    Descarrega um registo curado do Swiss-Prot através da API ExPASy e guarda-o
    localmente caso ainda não exista. Apresenta no terminal as propriedades
    bioquímicas, localização, referências cruzadas, sítios ativos, validação
    opcional de resíduos críticos e referências bibliográficas.

    Argumentos:
        uniprot_id (str): ID de acesso UniProt/Swiss-Prot.
        gene_name (str): Nome do gene.
        output_dir (str, opcional): Diretório onde o ficheiro `.txt` será guardado.
        expected_residues (dict, opcional): Dicionário com as posições e aminoácidos esperados a validar na sequência.

    Retorna:
        Bio.SwissProt.Record: Objeto com o registo Swiss-Prot lido do ficheiro local.

    Exemplo:
        >>> record = analyze_swissprot_record(
        ...     uniprot_id="P72156",
        ...     gene_name="atzA",
        ...     expected_residues={92: "F", 328: "N"}
        ... )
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

def strutural_analysis(pdb_id, letra_cadeia, residuos, pasta_pdb="pdb_dir", cofator=None, ligacoes=None):

    """
    Descarrega e analisa uma estrutura proteica em formato PDB. Remove as moléculas
    de água da cadeia indicada, verifica a presença do cofator e dos resíduos de
    interesse, calcula distâncias atómicas ao cofator, identifica outros ligandos
    presentes e determina a área de superfície acessível ao solvente (SASA) para
    os resíduos especificados.

    Argumentos:
        pdb_id (str): Identificador da estrutura no Protein Data Bank.
        letra_cadeia (str): Identificador da cadeia a analisar.
        residuos (list[int]): Lista com os números dos resíduos a verificar e analisar.
        pasta_pdb (str, opcional): Diretório onde o ficheiro PDB será guardado.
        cofator (str, opcional): Nome do cofator a procurar na cadeia.
        ligacoes (list[tuple], opcional): Lista de pares com o número do resíduo e o nome do átomo para cálculo de distância ao cofator.

    Retorna:
        None

    Exemplo:
        >>> strutural_analysis(
        ...     pdb_id="4V1X",
        ...     letra_cadeia="A",
        ...     residuos=[66, 68, 243, 276],
        ...     cofator="FE",
        ...     ligacoes=[(66, "NE2"), (68, "NE2")]
        ... )
    """
    
    pasta_pdb = Path(pasta_pdb)

    ficheiro = PDBList().retrieve_pdb_file(pdb_id, pdir=str(pasta_pdb), file_format="pdb")
    estrutura = PDBParser(QUIET=True).get_structure(pdb_id, ficheiro)
    cadeia = estrutura[0][letra_cadeia]

    # Remover moléculas de água (no PDB têm o tipo "W")
    for res in list(cadeia):
        if res.id[0] == "W":
            cadeia.detach_child(res.id)

    # 1. Os resíduos (e o cofator) estão presentes?
    print(f"=== 1. RESÍDUOS EM {pdb_id.upper()} (cadeia {letra_cadeia}) ===")
    atomo_cof = None

    if cofator is not None:
        cofator = cofator.upper()
        for res in cadeia:
            if res.get_resname().strip() == cofator:
                atomo_cof = list(res.get_atoms())[0]
                print(f"Cofator {cofator} presente (posição {res.id[1]})")
                break

    for num in residuos:
        if num in cadeia:
            nome = cadeia[num].get_resname().strip()
            print(f"{nome} {num}: presente")
        else:
            print(f"Resíduo {num}: NÃO encontrado")

    # 2. Distâncias dos resíduos ao sítio
    print("\n=== 2. DISTÂNCIAS (Å) ===")
    if ligacoes is not None and atomo_cof is not None:
        for num, atomo in ligacoes:
            dist = atomo_cof - cadeia[num][atomo]
            print(f"{cofator} - {num}({atomo}): {dist:.2f} Å")

    # 3A. O sítio está livre de substrato? (procurar ligandos além da água e do cofator)
    print("\n=== 3A. LIGANDOS ENCONTRADOS ===")
    encontrou = False
    for res in cadeia:
        nome = res.get_resname().strip()
        if res.id[0] != " " and nome != cofator:
            encontrou = True
            if atomo_cof is not None:
                distancias = []
                for atomo in res:
                    distancias.append(atomo_cof - atomo)
                print(f"{nome} {res.id[1]} -> dist. mínima ao {cofator}: {min(distancias):.2f} Å")
            else:
                print(f"{nome} {res.id[1]} presente")

    if not encontrou:
        print("Nenhum ligando encontrado.")

    # 3B. O sítio está livre/aberto ao solvente? (SASA)
    print(f"\n=== 3B. SASA NA CADEIA {letra_cadeia} (sonda 1,4 Å) ===")
    ShrakeRupley(probe_radius=1.4).compute(cadeia, level="R")
    for num in residuos:
        if num in cadeia:
            nome = cadeia[num].get_resname().strip()
            print(f"{nome} {num}: {cadeia[num].sasa:.3f} Å²")



def fetch_msa_sequences(email, accession_list, gene_name,
                        output_dir=os.path.join("..", "data", "msa", ""),
                        db="protein", rettype="gp"):

    """
    Descarrega uma lista de sequências do NCBI através da API Entrez, formata os
    cabeçalhos com o Accession ID e o nome do organismo, e guarda-as num único
    ficheiro FASTA pronto para alinhamento múltiplo. Caso o ficheiro já exista
    no destino, ignora o download.

    Argumentos:
        email (str): Endereço de e-mail para identificação junto dos servidores do NCBI.
        accession_list (list[str]): Lista de códigos de acesso das sequências a descarregar.
        gene_name (str): Nome do gene utilizado para compor o nome do ficheiro de saída.
        output_dir (str, opcional): Diretório onde o ficheiro `.fasta` será guardado.
        db (str, opcional): Base de dados do NCBI a consultar.
        rettype (str, opcional): Formato de retorno do registo pedido ao Entrez.

    Retorna:
        str: Caminho completo para o ficheiro `.fasta` guardado (ou já existente).

    Exemplo:
        >>> ficheiro_msa = fetch_msa_sequences(
        ...     email="aluno@uminho.pt",
        ...     accession_list=["WP_003112345.1", "AAC64663.1"],
        ...     gene_name="atzA"
        ... )
    """
    
    os.makedirs(output_dir, exist_ok=True)
    output_file = os.path.join(output_dir, f"{gene_name}_SEQS_FOR_MSA.fasta")

    Entrez.email = str(email)

    if not os.path.exists(output_file):
        print(f"A descarregar {len(accession_list)} sequências para o MSA de {gene_name}...")
        registos_limpos = []

        for acc in accession_list:
            handle = Entrez.efetch(db=db, id=acc, rettype=rettype, retmode="text")
            if rettype == "fasta":
                record = SeqIO.read(handle, "fasta")
            else:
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
    output_dir=os.path.join("..", "data", "msa", ""),
    mafft_path=r"C:\tools\mafft\mafft.bat",
):

    """
    Executa o alinhamento múltiplo de sequências através do programa MAFFT com a
    opção automática e guarda o resultado num ficheiro FASTA. Caso o ficheiro de
    alinhamento já exista no destino, reutiliza-o sem voltar a correr o programa.

    Argumentos:
        input_fasta (str): Caminho para o ficheiro FASTA com as sequências a alinhar.
        output_filename (str, opcional): Nome do ficheiro FASTA onde será guardado o alinhamento.
        output_dir (str, opcional): Diretório onde o ficheiro de saída será guardado.
        mafft_path (str, opcional): Caminho para o executável do MAFFT.

    Retorna:
        str: Caminho completo para o ficheiro `.fasta` com o alinhamento gerado (ou já existente).

    Exemplo:
        >>> alinhamento = run_msa_mafft(
        ...     input_fasta="../data/msa/atzA_SEQS_FOR_MSA.fasta",
        ...     output_filename="atzA_alinhado.fasta"
        ... )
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
    output_dir=os.path.join("..", "results", "", "figuras"),
):
    """
    Lê um ficheiro de alinhamento múltiplo em formato FASTA, calcula a sequência
    de consenso e a fração de conservação de cada coluna, gera um gráfico de
    barras com o perfil de conservação e guarda a imagem em formato PNG.

    Argumentos:
        alignment_file (str): Caminho para o ficheiro de alinhamento múltiplo em formato FASTA.
        gene_name (str): Nome do gene utilizado para compor o nome do ficheiro de imagem.
        output_dir (str, opcional): Diretório onde o gráfico gerado será guardado.

    Retorna:
        tuple[str, str]: Tuplo contendo a sequência de consenso e o caminho completo para a imagem guardada.

    Exemplo:
        >>> consensus, img_file = plot_conservation_profile(
        ...     alignment_file="../data/msa/atzA_alinhado.fasta",
        ...     gene_name="atzA"
        ... )
    """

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


    # 3. Desenhar e guardar o gráfico
    cols = range(1, len(conservation) + 1)
    cores = ["#2c6b63" for c in cols]

    fig, ax = plt.subplots(figsize=(10, 4))
    ax.bar(cols, conservation, color=cores, width=0.85)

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
    output_dir=os.path.join("..", "data", "msa", ""),
    output_dir_img=os.path.join("..", "results", "", ""),
    model="blosum62",          
    suffix=None,               
    figsize=(11, 6),
    label_space=0.65,
):

    """
    Infere uma árvore filogenética pelo método Neighbor-Joining a partir de um
    alinhamento múltiplo e guarda-a em formato Newick caso o ficheiro ainda não
    exista. De seguida, lê a árvore, enraíza-a no ponto médio, ordena os ramos e
    guarda a representação gráfica em formato PNG.

    Argumentos:
        alignment_file (str): Caminho para o ficheiro de alinhamento múltiplo em formato FASTA.
        gene_name (str): Nome do gene utilizado para nomear os ficheiros de saída.
        output_dir (str, opcional): Diretório onde o ficheiro Newick da árvore será guardado.
        output_dir_img (str, opcional): Diretório onde a imagem da árvore será guardada.
        model (str, opcional): Modelo de matriz de substituição utilizado no cálculo das distâncias.
        suffix (str, opcional): Prefixo alternativo para nomear os ficheiros de saída em substituição de `gene_name`.
        figsize (tuple[int, int], opcional): Largura e altura da figura em polegadas.
        label_space (float, opcional): Espaço adicional reservado à direita para os rótulos da árvore.

    Retorna:
        tuple[str, str]: Tuplo contendo o caminho para o ficheiro Newick da árvore e o caminho para a imagem guardada.

    Exemplo:
        >>> tree_file, img_file = build_phylogenetic_tree(
        ...     alignment_file="../data/msa/atzA_alinhado.fasta",
        ...     gene_name="atzA"
        ... )
    """
     
    os.makedirs(output_dir, exist_ok=True)
    tag = suffix or gene_name
    tree_file = os.path.join(output_dir, f"{tag}_pipe.treefile")
    img_file = os.path.join(output_dir_img, f"{tag}_pipe_tree.png")

    # 1. Inferir a árvore Neighbor-Joining com BLOSUM62 (com cache)
    if not os.path.exists(tree_file):
        random.seed(42) 
        aln = AlignIO.read(alignment_file, "fasta")
        for record in aln:
            record.seq = record.seq.upper()
        calc = DistanceCalculator(model)
        dm = calc.get_distance(aln)
        tree_nj = DistanceTreeConstructor().nj(dm)

        # Calcular bootstrap 1000
        construtor = DistanceTreeConstructor(calc, "nj")
        replicas = list(bootstrap_trees(aln, 1000, construtor))
        tree_nj = get_support(tree_nj, replicas)

        for clade in tree_nj.find_clades():
            if clade.name and clade.name.startswith("Inner"):
                clade.name = ""

        Phylo.write(tree_nj, tree_file, "newick")

    # 2. Ler, enraizar no ponto médio e ordenar
    tree = Phylo.read(tree_file, "newick")
    tree.root_at_midpoint()
    tree.ladderize()

   # 3. Desenhar com espaço reservado à direita para os nomes
    max_depth = max(tree.depths().values())
    fig, ax = plt.subplots(figsize=figsize)
    Phylo.draw(tree, axes=ax,  branch_labels=lambda c: f"{c.confidence:.0f}" if c.confidence is not None else "", do_show=False,)
    ax.set_xlim(-0.02 * max_depth, max_depth * (1 + label_space))
    plt.tight_layout()
    plt.savefig(img_file, dpi=300, bbox_inches="tight")
    plt.close(fig)

    return tree_file, img_file