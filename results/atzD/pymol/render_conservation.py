"""Map MSA identity fractions to a separate copy of the AtzD crystal structure.
Run after render_atzD.py, from the project root.
"""
from pathlib import Path
import csv
from pymol import cmd
root=next((x for x in (Path.cwd(),Path.cwd().parent) if (x/"data/pdb/4BVR.pdb").exists()),None)
if root is None:
    root=Path(__file__).resolve().parents[3]
here=root/"results/atzD/pymol"
fig=root/"results/atzD/figuras"
with open(root/"results/atzD/tables/atzD_blast_conservation.csv") as f:
    fractions={int(row["posição"]):float(row["fração_idêntica"]) for row in csv.DictReader(f)}
cmd.reinitialize()
cmd.load(str(here/"AtzD_estruturas.pse"))
cmd.disable("all")
cmd.delete("cons_ca")
cmd.create("cons_ca","ca and (polymer.protein or resn WDL)")
cmd.hide("everything","cons_ca")
cmd.enable("cons_ca")
# Replace B values only on this separate visualization object, never in the raw PDB.
for pos,val in fractions.items():
    cmd.alter(f"cons_ca and polymer.protein and resi {pos}",f"b={val}")
cmd.spectrum("b","red_white_blue","cons_ca and polymer.protein",minimum=0,maximum=1,byres=1)
cmd.show("cartoon","cons_ca and polymer.protein")
cmd.set("cartoon_transparency",0.54,"cons_ca")
sites="40+52+83+162+194+232+295+320+324+343+344+345"
sel=f"cons_ca and polymer.protein and resi {sites}"
cmd.show("sticks",sel)
# Glycine has no side chain; CA spheres preserve positions.
cmd.show("spheres","cons_ca and resi 344+345 and name CA")
cmd.set("sphere_scale",0.25,"cons_ca and resi 344+345 and name CA")
cmd.show("sticks","cons_ca and resn WDL")
cmd.color("yellow","cons_ca and resn WDL")
cmd.set("label_color","black","cons_ca")
cmd.set("label_size",16)
cmd.label("cons_ca and resi 194+320+324+345+232+40 and name CA",'"%s%s" % (resn,resi)')
cmd.orient(f"({sel}) and name CA or (cons_ca and resn WDL)")
cmd.zoom(f"({sel}) or (cons_ca and resn WDL)",buffer=4)
cmd.scene("07_MSA_conservation","store")
cmd.png(str(fig/"F7_AtzD_conservacao_bolso.png"),width=1550,height=1150,dpi=180,ray=1,quiet=1)
cmd.scene("03_Active_site","recall")
cmd.save(str(here/"AtzD_estruturas.pse"))
print("Conservation mapped, figure and seventh scene saved.")
