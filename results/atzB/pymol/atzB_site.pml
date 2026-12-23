load AF-P95442.pdb, atzB
hide everything
show cartoon, atzB
spectrum b, rainbow_rev, atzB, minimum=50, maximum=100
select site, atzB and resi 74+76+245+248+280+331
show sticks, site
color orange, site and elem C
label site and name CA, resn+resi
set label_size, 14
bg_color white
ray 1600,1200
# png atzB_site.png
