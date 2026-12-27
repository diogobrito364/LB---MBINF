# Caracterização bioinformática de atzD
**Jakes Peñagarikano | Laboratórios de Bioinformática 2026/2027 — Universidade do Minho | 1.ª consulta, 27 de dezembro de 2026**

## Objetivo e metodologia
A AtzD (P58329; AAK50331.1) catalisa a abertura hidrolítica do anel do ácido cianúrico (EC 3.5.2.15; RHEA:70363), produto da atuação sequencial de AtzA, AtzB e AtzC. O objetivo consistiu em validar a sequência de referência, caracterizar a família e a arquitetura proteica, estudar a homologia, localização e conservação dos resíduos funcionais e produzir uma filogenia preliminar.

Os registos GenBank U66917.2, RefSeq NC_004956.1, UniProt P58329 e estruturas PDB foram obtidos por consultas programáticas e preservados em cache. Os XML originais das pesquisas BLASTp efetuadas por Jakes foram analisados com Biopython. Aplicaram-se limiares E-value ≤ 10⁻¹⁰ e cobertura ≥ 80%; a cobertura corresponde à união das posições da query nos HSP significativos. Foram selecionadas sequências representativas completas, verificadas contra os segmentos BLAST, para alinhamento MAFFT. A inferência preliminar utilizou Neighbor-Joining, distâncias BLOSUM62 com gaps ignorados par a par, 1000 réplicas bootstrap e semente 42; a raiz no ponto médio é apenas uma opção gráfica. Foram consultadas as anotações InterPro/Pfam e realizado InterProScan web. A localização foi avaliada por SignalP, DeepTMHMM e PSORTb. Bio.PDB e PyMOL foram utilizados para medidas e visualizações estruturais.

## Passo 1 — Identidade e contexto genómico
O plasmídeo pADP-1 tem 108 845 pb. O CDS de atzD situa-se na cadeia positiva entre 101 053 e 102 144 e contém 1 092 pb, incluindo o codão stop. As traduções de AAK50331.1, WP_011117191.1 e P58329 coincidem integralmente (363 aa). A AtzD tem evidência experimental ao nível proteico (UniProt PE 1) e catalisa a reação cianurato + H₂O → 1-carboxibiureto + H⁺.

Na anotação histórica, atzD, atzE e atzF são adjacentes e orientados no mesmo sentido, enquanto o regulador AtzR (orf99) está a montante em sentido divergente. A região intergénica tem 199 pb. A organização clássica atzDEF foi refinada pela identificação de genes parceiros (atzDGEHF) em estudos posteriores [1,4]. A vizinhança é compatível com expressão coordenada, mas não prova co-transcrição nem transferência mediada por um elemento de inserção específico.

![Contexto genómico (GenBank)](figuras/atzD_context_genbank.png)

## Passo 2 — Homólogos e especificidade
| Base | Hits | Passam os filtros | Identidade | Cobertura |
|---|---:|---:|---:|---:|
| Swiss-Prot | 19 | 19 | 34,55–100% | 95,32–100% |
| NR | 50 | 50 | 62,43–100% | 93,66–100% |

Entre os 19 hits Swiss-Prot há 13 CAH curadas (incluindo a referência), três BAH (barbiturases) e três CyAH de especificidade não definida na anotação. Os resíduos de reconhecimento R194, T320, R324, G344, G345 formam uma assinatura RTRGG em 12 CAH e nos 13 candidatos NR selecionados; W6RJ11 é uma CAH com RSRGG. As BAH têm NHKVS ou NHKVA. A assinatura, o alinhamento, a anotação e a atividade experimental devem ser considerados em conjunto: elevada identidade ou maquinaria catalítica conservada não estabelece o substrato. ABK41866 (registo atribuído a Arthrobacter sp. AD25) tem 362/363 posições idênticas à referência (99,72%, cobertura 100%). É retido apesar de ser anotado como parcial, porque abrange a query completa; a proveniência taxonómica deve ser confirmada. O dado apoia, mas não demonstra, transferência horizontal.

## Passo 3 — Função, domínios, estrutura e localização
### Bioquímica
A massa molecular média calculada é 38 199,88 Da, pI 5,74, GRAVY 0,025 e carga estimada −10,17 a pH 7; o índice de instabilidade de 48,07 é uma predição e não uma medição. O máximo de hidropatia Kyte–Doolittle em janela de 19 resíduos é 1,40. Segundo UniProt, a enzima é um homotetrâmero, inibido por ácido barbitúrico. Kₘ de 23 e 57 µM e kcat de 73 e 6,8 s⁻¹ para ácido cianúrico foram reportados em estudos diferentes [2,3]. Não se deve confundir a função de cada ligando com atividade catalítica.

### InterProScan e centro ativo
A execução de InterProScan 6.0.3.0 (InterPro 111.0, 27/12/2026, job iprscan6-R20261227-152343-0888-8926673-p1m) devolveu 13 correspondências, sete de métodos clássicos e seis suplementares InterPro-N. Pfam PF09663 (6–362; E = 1,2 × 10⁻¹⁴⁰) identifica IPR014086, família cianurato hidrolase/barbiturase. CATH-Gene3D identifica IPR043008 (1–106), IPR043006 (107–253) e IPR043007 (254–363). NCBIFAM NF052395 (4–362; E = 1,9 × 10⁻¹⁵⁷) e TIGR02714 (4–363; E = 1,2 × 10⁻¹⁹⁷) sustentam a anotação. Probabilidades InterPro-N e o score HAMAP não são E-values. A arquitetura de três unidades repetidas (Toblerone fold) difere do barril TIM de AtzA/B/C.

As díades Ser–Lys na numeração de referência são K40/S83, K162/S232 e K295/S343; R52, R194 e R324 são posições relevantes no centro ativo. Em 4BVR as distâncias NZ–OG são 3,07, 2,88 e 2,90 Å. A geometria não determina por si só a serina nucleofílica; a literatura usa numeração histórica. As estruturas de raio-X 4BVQ, 4BVR, 4BVS e 4BVT apresentam RMSD de Cα de 0,420, 0,000, 0,205 e 0,291 Å face a 4BVR. Mg²⁺ está a cerca de 12,4–12,7 Å dos ligandos, sustentando um papel estrutural, não uma ligação metálica direta ao substrato [3].

![Centro ativo de AtzD (4BVR), PyMOL](figuras/F3_AtzD_centro_ativo.png)

### Localização subcelular
| Ferramenta e parâmetros | Resultado observado |
|---|---|
| SignalP 6.0, Other, Fast | OTHER = 1,000000; todas as classes de SP = 0,000000 |
| DeepTMHMM 1.0.57 | GLOB; 0 TMR; inside 1–363 |
| PSORTb 3.0.3, Gram-negative | Unknown; todos os compartimentos = 2,00; Signal não detetou SP; ModHMM registou uma hélice interna |

A ausência de SP em SignalP e de segmentos transmembranares em DeepTMHMM, juntamente com a estrutura globular experimental, sustenta uma localização solúvel, provavelmente citoplasmática. PSORTb é inconclusivo e não confirma a localização; a discrepância de ModHMM não estabelece uma proteína de membrana. Preservam-se os resultados originais InterProScan e SignalP e as transcrições dos relatórios visíveis PSORTb/DeepTMHMM. Predições não equivalem a validação experimental [5–8].

## Passo 4 — Alinhamento múltiplo e filogenia preliminar
O MSA de 32 sequências (19 Swiss-Prot, 13 representantes NR) tem 414 colunas. As três BAH formam um clado de suporte bootstrap 100%, tal como o par P58329–ABK41866; a diferença deste par é M339T. K162, S232, K295, S343 e R52 são invariantes na amostra, e K40/S83 conservados em 31/32 sequências. Algumas posições de reconhecimento variam mais que os resíduos catalíticos gerais. A árvore tem vários nós internos com suporte inferior a 50%; não representa a filogenia de espécies. A elevada similaridade entre géneros distintos é compatível com HGT, mas comparar marcadores 16S/rpoB dos mesmos hospedeiros e confirmar as atribuições taxonómicas é necessário antes de aprofundar o mecanismo.

![Árvore NJ de homólogos selecionados](figuras/atzD_blast_selected_tree.png)

![Conservação do MSA mapeada em 4BVR (vermelho 0%; branco 50%; azul 100%; amarelo: ligando)](figuras/F7_AtzD_conservacao_bolso.png)

## Continuação para janeiro
As análises dos passos 5–7 estão parcialmente adiantadas no notebook (região intergénica, estrutura experimental, SASA, Mg²⁺, conservação e variantes descritas em literatura). A posição dos promotores e dos locais de ligação de reguladores, a filogenia de hospedeiros e o estudo de engenharia enzimática adicional permanecem por validar. Nenhuma etapa pendente é apresentada como concluída.

## Créditos e reprodutibilidade
Jakes Peñagarikano: gene atribuído e execução original de BLASTp Swiss-Prot e NR. ChatGPT: assistência substancial na preparação de código, análise, organização de resultados, execução das ferramentas web, visualização PyMOL, teste e redação de interpretações. A análise está documentada no notebook, os inputs em data/ e os resultados/figuras/predições em results/atzD/. O uso de IA e os resultados devem ser revistos pelo autor, verificando as fontes primárias. Os papéis dos outros membros constam do README do grupo; este relatório refere-se apenas à contribuição atzD.

## Teste de reprodutibilidade
**Teste local de reprodutibilidade (27/12/2026):** ambiente virtual novo Python 3.12.16 com dependências de `requirements_atzD.txt`, cache completa e `ALLOW_NETWORK=False`. Todas as células de código foram executadas sequencialmente num processo Python em ambiente limpo, sem erros. A execução com kernel Jupyter via nbclient não foi possível no ambiente de execução devido à restrição de sockets ZeroMQ (TCP e IPC); falta a validação cruzada em Jupyter/Desktop de um colega. Os outputs foram preservados e o notebook foi validado com nbformat.

## Referências
1. Martinez et al. (2001), [sequenciação de pADP-1](https://doi.org/10.1128/JB.183.19.5684-5697.2001).
2. Fruchey et al. (2003), [caracterização de AtzD](https://doi.org/10.1128/AEM.69.6.3653-3657.2003).
3. Peat et al. (2013), [estrutura e mutagénese](https://doi.org/10.1111/mmi.12249); [UniProt P58329](https://www.uniprot.org/uniprotkb/P58329/entry) e [RCSB PDB 4BVR](https://www.rcsb.org/structure/4BVR).
4. Esquirol et al. (2018), [AtzG](https://pmc.ncbi.nlm.nih.gov/articles/PMC5961051/); [AtzH](https://pmc.ncbi.nlm.nih.gov/articles/PMC6219798/).
5. Blum et al. (2026), [InterProScan 6](https://doi.org/10.1093/bioadv/vbag141); [resultado](https://www.ebi.ac.uk/interpro/result/InterProScan/iprscan6-R20261227-152343-0888-8926673-p1m/).
6. [DTU SignalP 6.0](https://services.healthtech.dtu.dk/services/SignalP-6.0/).
7. Hallgren et al. (2022), [DeepTMHMM](https://doi.org/10.1101/2022.04.08.487609).
8. Yu et al. (2010), [PSORTb 3.0](https://psort.org/psortb/).
