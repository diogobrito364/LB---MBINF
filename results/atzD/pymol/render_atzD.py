"""Generate figures and an editable PyMOL session from the experimental PDB files.
Run in the project root: python results/atzD/pymol/render_atzD.py
Or in the PyMOL command window: run results/atzD/pymol/render_atzD.py
"""
from pathlib import Path
from pymol import cmd
import os

# Also works when the PyMOL GUI executes the file from the project root.
source_name=globals().get("__file__")
if source_name and Path(source_name).name=="render_atzD.py":
    here=Path(source_name).resolve().parent
    root=here.parents[2]
else:
    root=next((x for x in (Path.cwd(),Path.cwd().parent) if (x/"data"/"pdb"/"4BVR.pdb").exists()),None)
    if root is None:
        raise FileNotFoundError("Open the project root in PyMOL before running the script.")
    here=root/"results"/"atzD"/"pymol"
pdb=root/"data"/"pdb"
fig=root/"results"/"atzD"/"figuras"
fig.mkdir(exist_ok=True,parents=True)
cmd.reinitialize()
cmd.bg_color("white")
cmd.set("ray_opaque_background",1)
cmd.set("antialias",2)
cmd.set("ray_shadows",0)
cmd.set("orthoscopic",1)
cmd.set("ray_trace_mode",0)
cmd.set("specular",0.18)
cmd.set("ambient",0.44)
cmd.set("direct",0.72)
cmd.set("cartoon_fancy_helices",1)
cmd.set("cartoon_flat_sheets",1)
cmd.set("stick_radius",0.19)
cmd.set("sphere_scale",0.40)
cmd.set("label_color","black")
cmd.set("label_outline_color","white")
cmd.set("label_size",19)
cmd.set("dash_color","gray30")
cmd.set("dash_width",2.4)
cmd.set("dash_gap",0.25)
cmd.set_color("unitA",[0.18,0.44,0.66])
cmd.set_color("unitB",[0.18,0.65,0.52])
cmd.set_color("unitC",[0.91,0.59,0.22])
cmd.set_color("catalyticLys",[0.23,0.42,0.72])
cmd.set_color("catalyticSer",[0.87,0.32,0.48])
cmd.set_color("substrate",[0.92,0.63,0.13])
cmd.set_color("argcontact",[0.22,0.70,0.67])
cmd.set_color("phosphate",[0.50,0.31,0.80])
cmd.set_color("barbiturate",[0.83,0.29,0.31])
cmd.set_color("melamine",[0.20,0.60,0.70])
for name,pid in [("ca","4BVR"),("po4","4BVQ"),("ba","4BVT"),("mel","4BVS")]:
    cmd.load(str(pdb/f"{pid}.pdb"),name)
    cmd.remove(f"{name} and not chain A")
    cmd.remove(f"{name} and not (polymer.protein and resi 1-363 or resn WDL+PO4+MG+BR8+AX2)")
    cmd.hide("everything",name)

# Use the same positions and no outlier rejection: structures share the P58329 sequence.
for name in ["po4","ba","mel"]:
    cmd.align(f"{name} and name CA", "ca and name CA",cycles=0,quiet=1)

cmd.load(str(pdb/"4BVR_assembly1.pdb"),"assembly")
for state,prefix in [(1,"tet1"),(2,"tet2")]:
    for chain,col in [("A","unitA" if state==1 else "unitC"),("B","unitB" if state==1 else "violetpurple")]:
        obj=f"{prefix}_{chain}"
        cmd.create(obj,f"assembly and chain {chain} and (polymer.protein and resi 1-363 or resn WDL)",state,1)
        cmd.color(col,obj)
cmd.delete("assembly")

def clean():
    cmd.hide("everything","all")
    cmd.disable("all")
    cmd.set("cartoon_transparency",0)
    cmd.set("transparency",0)

def atom_colors(sel,carbon):
    cmd.color(carbon,sel)
    cmd.color("red",f"({sel}) and elem O")
    cmd.color("blue",f"({sel}) and elem N")
    cmd.color("yellow",f"({sel}) and elem S")

def export(name,scene):
    cmd.scene(scene,"store")
    cmd.png(str(fig/f"{name}.png"),width=1550,height=1150,dpi=180,ray=1,quiet=1)
    print(f"Rendered: {name}",flush=True)

# 1. Three repeated units + ligand + structural Mg.
clean()
cmd.enable("ca")
cmd.show("cartoon","ca and polymer.protein")
for lo,hi,c in [(1,106,"unitA"),(107,253,"unitB"),(254,363,"unitC")]:
    cmd.color(c,f"ca and resi {lo}-{hi} and polymer.protein")
cmd.show("sticks","ca and resn WDL");atom_colors("ca and resn WDL","substrate")
cmd.show("spheres","ca and resn MG");cmd.color("hotpink","ca and resn MG");cmd.set("sphere_scale",0.6,"ca and resn MG")
cmd.orient("ca and polymer.protein");cmd.zoom("ca and polymer.protein",buffer=3)
export("F1_AtzD_Toblerone","01_Toblerone")

# 2. Tetramer, reconstructed from biological assembly file, not just asymmetric unit.
clean()
for name in ["tet1_A","tet1_B","tet2_A","tet2_B"]:
    cmd.enable(name);cmd.show("cartoon",f"{name} and polymer.protein")
    cmd.show("sticks",f"{name} and resn WDL")
    atom_colors(f"{name} and resn WDL","substrate")
cmd.orient("tet* and polymer.protein");cmd.zoom("tet* and polymer.protein",buffer=4)
export("F2_AtzD_tetramero","02_Tetramer")

# 3. Six residues and three arginines, ligand, distances of Ser-Lys pairs.
clean();cmd.enable("ca")
cmd.color("gray80","ca and polymer.protein");cmd.show("cartoon","ca and polymer.protein")
cmd.set("cartoon_transparency",0.77,"ca")
for rs,co in [("40+162+295","catalyticLys"),("83+232+343","catalyticSer"),("52+194+324","argcontact")]:
    s=f"ca and resi {rs} and not name C+O+N"
    cmd.show("sticks",s);atom_colors(s,co)
    cmd.label(f"ca and resi {rs} and name CA",'"%s%s" % (resn,resi)')
cmd.show("sticks","ca and resn WDL");atom_colors("ca and resn WDL","substrate")
for k,s in [(40,83),(162,232),(295,343)]:
    obj=f"dyad_{k}_{s}"
    cmd.distance(obj,f"ca and resi {k} and name NZ",f"ca and resi {s} and name OG")
    cmd.hide("labels",obj)
    cmd.set("dash_color","gray35",obj)
cmd.orient("ca and resn WDL or ca and resi 40+83+162+232+295+343+52+194+324 and name CA")
cmd.zoom("ca and resn WDL or ca and resi 40+83+162+232+295+343+52+194+324",buffer=4)
export("F3_AtzD_centro_ativo","03_Active_site")

# 4. Same protein, aligned ligands from three additional crystal structures.
clean()
for name,lig,col in [("ca","WDL","substrate"),("po4","PO4","phosphate"),("ba","BR8","barbiturate"),("mel","AX2","melamine")]:
    cmd.enable(name)
    cmd.show("sticks",f"{name} and resn {lig}")
    cmd.color(col,f"{name} and resn {lig}")
    cmd.set("stick_radius",0.19,f"{name} and resn {lig}")
cmd.show("cartoon","ca and polymer.protein");cmd.color("gray80","ca and polymer.protein");cmd.set("cartoon_transparency",0.83,"ca")
for rs in ["194","320","324","344","345"]:
    s=f"ca and resi {rs} and not name C+O+N"
    cmd.show("sticks",s)
    atom_colors(s,"argcontact")
    cmd.label(f"ca and resi {rs} and name CA",'"%s%s" % (resn,resi)')
# Separate the neighbouring labels of Thr320 and Gly344 in the projected view.
cmd.show("spheres","ca and resi 344+345 and name CA")
cmd.set("sphere_scale",0.26,"ca and resi 344+345 and name CA")
cmd.set("label_position",[-1.4,0.8,0],"ca and resi 320 and name CA")
cmd.set("label_position",[1.2,-1.1,0],"ca and resi 344 and name CA")
cmd.set("label_size",16)
cmd.orient("ca and resn WDL or ca and resi 194+320+324+344+345 and name CA")
cmd.zoom("ca and resn WDL or ca and resi 194+320+324+344+345",buffer=3.0)
export("F4_AtzD_ligandos_sobrepostos","04_Ligands")
cmd.set("label_size",19)

# 5. Show substrate and Mg separation, and the structural metal coordination region.
clean();cmd.enable("ca")
cmd.show("cartoon","ca and polymer.protein");cmd.color("gray80","ca and polymer.protein")
cmd.set("cartoon_transparency",0.66,"ca")
cmd.show("spheres","ca and resn MG");cmd.color("hotpink","ca and resn MG");cmd.set("sphere_scale",0.8,"ca and resn MG")
cmd.show("sticks","ca and resn WDL");atom_colors("ca and resn WDL","substrate")
sel="byres ((ca and polymer.protein) within 3.0 of (ca and resn MG))"
cmd.show("sticks",sel);atom_colors(sel,"unitC")
cmd.label(f"({sel}) and name CA",'"%s%s" % (resn,resi)')
cmd.orient("ca and resn MG+WDL or ("+sel+")")
cmd.zoom("ca and resn MG+WDL or ("+sel+")",buffer=6)
export("F5_AtzD_magnesio","05_Structural_metal")

# 6. Surface in isolated chain: approximate accessibility, not proven channel.
clean();cmd.enable("ca")
cmd.show("surface","ca and polymer.protein");cmd.color("gray80","ca and polymer.protein")
cmd.set("transparency",0.34,"ca and polymer.protein")
cmd.color("unitA","ca and polymer.protein and resi 1-106")
cmd.color("unitB","ca and polymer.protein and resi 107-253")
cmd.color("unitC","ca and polymer.protein and resi 254-363")
cmd.show("sticks","ca and resn WDL");atom_colors("ca and resn WDL","substrate")
cmd.orient("ca and polymer.protein");cmd.zoom("ca and polymer.protein",buffer=2)
export("F6_AtzD_superficie","06_Surface")
cmd.scene("03_Active_site","recall")
cmd.save(str(here/"AtzD_estruturas.pse"))
print("PyMOL session saved.",flush=True)
