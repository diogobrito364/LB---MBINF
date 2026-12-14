# ==============================================================================
# SCRIPT PYMOL: AVALIACAO ESTRUTURAL DA ATZA (PDB: 4V1X - CADEIA A)
# Referencia: UniProt P72156 | Resolucao: 2.20 A | Dominio: PF01979
# ==============================================================================
# Teclas de navegacao apos correr o script:
#   F1 -> Topico 3.2.1: Integridade da esfera catalitica e coordenacao do Fe2+
#   F2 -> Topico 3.2.2: Ligando co-cristalizado (PEG 1475) e estado apo
#   F3 -> Topico 3.2.3: Exposicao ao solvente (SASA) e canal de acesso ao bolso
#   F4 -> Seccao 3.3:   Sintese 3D (Barril TIM, centro ativo, especificidade e Glu125)
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. CARREGAMENTO E LIMPEZA BASE (MANTENDO O FERRO VISIVEL)
# ------------------------------------------------------------------------------

# Remover moleculas de agua e isolar a cadeia A
remove resn HOH
remove not chain A

# Estilo base: barril TIM (beta/alpha)8 em cartoon semitransparente
hide everything
show spheres, resn FE
bg_color white

show cartoon, chain A
color gray80, chain A
set cartoon_transparency, 0.40, chain A

# Cofator metalico Fe2+ como esfera vermelha (Seccao 3.3)
select fe_ion, chain A and resn FE
color red, fe_ion
set sphere_scale, 0.45, fe_ion
label fe_ion, "Fe2+"

# ==============================================================================
# TOPICO 1 (3.2.1): INTEGRIDADE DA ESFERA CATALITICA E COORDENACAO DO Fe2+
# ==============================================================================
# Residuos conservados: His66, His68, His243, His276 e Asp327 (Laranja - Seccao 3.3)
select cat_res, chain A and resi 66+68+243+276+327

show sticks, cat_res
color orange, cat_res
util.cnc("cat_res")
label cat_res and name CA, "%s%s" % (resn, resi)

# Distancias de coordenacao ao Fe2+ em 4V1X:
# Asp327 (2.49 A), His66 (2.77 A), His68 (2.90 A), His243 (3.03 A), His276 (2.89 A)
distance d_D327, fe_ion, (chain A and resi 327 and name OD1)
distance d_H66,  fe_ion, (chain A and resi 66  and name NE2)
distance d_H68,  fe_ion, (chain A and resi 68  and name NE2)
distance d_H243, fe_ion, (chain A and resi 243 and name NE2)
distance d_H276, fe_ion, (chain A and resi 276 and name NE2)

color yellow, d_*
set dash_width, 2.5
set label_size, 13
set label_color, black

zoom (cat_res or fe_ion), buffer=5
scene F1, store, T1_Esfera_Catalitica

# ==============================================================================
# TOPICO 2 (3.2.2): LIGANDO CO-CRISTALIZADO (PEG) E ESTADO APO
# ==============================================================================
# Aditivo de cristalizacao detetado (raio <= 5.0 A): PEG (polietilenoglicol, resi 1475)
select aditivo_PEG, chain A and resn PEG and resi 1475

# Bolso periferico ocupado pelo PEG: Met256, Glu260, Glu263, Cys264, Lys283, Leu287
select bolso_periferico, chain A and resi 256+260+263+264+283+287

# Segunda regiao superficial: Arg282, Glu314, Arg318
select regiao_superficial_2, chain A and resi 282+314+318

show sticks, aditivo_PEG
color magenta, aditivo_PEG

show sticks, bolso_periferico or regiao_superficial_2
color gray60, bolso_periferico
color lightblue, regiao_superficial_2
util.cnc("bolso_periferico or regiao_superficial_2")

# Distancia entre o centro catalitico (Fe2+) e o aditivo PEG (confirma estado apo)
distance dist_Fe_PEG, fe_ion, aditivo_PEG
color magenta, dist_Fe_PEG

zoom (fe_ion or aditivo_PEG or bolso_periferico), buffer=6
scene F2, store, T2_Aditivo_PEG_Estado_Apo

# Esconder o aditivo periferico e a distancia auxiliar para limpar a vista do bolso ativo
hide sticks, aditivo_PEG or bolso_periferico or regiao_superficial_2
disable dist_Fe_PEG

# ==============================================================================
# TOPICO 3 (3.2.3 & 3.3): EXPOSICAO AO SOLVENTE (SASA) E BOLSO DE ESPECIFICIDADE
# ==============================================================================
# 1. Calculo de area acessivel ao solvente (raio de sonda = 1.4 A) na consola
set solvent_radius, 1.4
set dot_solvent, 1

print "--- AVALIACAO SASA (4V1X, cadeia A, sonda 1.4 A) ---"
get_area (chain A and resi 66)
get_area (chain A and resi 68)
get_area (chain A and resi 327)
get_area (chain A and resi 331)
get_area (chain A and resi 243)
get_area (chain A and resi 276)
get_area (chain A and resi 84)

# 2. Determinantes de especificidade (Phe84, Asn328, Ser331) a VERDE (Seccao 3.3)
select bolso_especificidade, chain A and resi 84+328+331
show sticks, bolso_especificidade
color green, bolso_especificidade
util.cnc("bolso_especificidade")
label bolso_especificidade and name CA, "%s%s" % (resn, resi)

# 3. Substituicao periferica externa (Glu125) a AZUL (Seccao 3.3)
select mutacao_externa, chain A and resi 125
show sticks, mutacao_externa
color blue, mutacao_externa
util.cnc("mutacao_externa")
label mutacao_externa and name CA, "%s%s" % (resn, resi)

# 4. Superficie molecular semitransparente para evidenciar o centro enterrado e o canal estreito
show surface, chain A
set surface_color, gray90, chain A
set transparency, 0.70, chain A

# Vista F3: Zoom no canal estreito de acesso (Phe84 a entrada vs. centro enterrado)
zoom (fe_ion or cat_res or bolso_especificidade), buffer=6
scene F3, store, T3_SASA_Canal_Bolso

# Vista F4: Sintese tridimensional completa da subunidade (Seccao 3.3)
zoom chain A, buffer=2
scene F4, store, S3_3_Sintese_Tridimensional

# Iniciar na vista F3 (Exposicao ao solvente e bolso catalitico/especificidade)
scene F3, recall