# PyMOL render for JCIM TOC (left panel): E6 zinc-finger pocket + LxxLL peptide + a docked pose
# Camera: orient -> turn y45/z40 (peptide diagonal, fills panel) -> zoom -4 (pocket close-up)
# Usage: pymol -cq scripts/toc_render.pml
reinitialize
load templates/rec_clean.pdb, rec
load templates/zn1.pdb, zn1
load templates/zn2.pdb, zn2
load templates/peptide_LxxLL.pdb, pep
load docking/4XR8_poses/CHEMBL848.pdb, lig

hide everything
bg_color white
set ray_opaque_background, 1
set ray_shadows, 1
set orthoscopic, 1

# receptor: gray cartoon + light steel surface, semi-transparent
show cartoon, rec
color gray80, rec and elem C
color firebrick, rec and elem O
color royal, rec and elem N
show surface, rec
set surface_color, 0xB9CCDD, rec
set transparency, 0.52, rec

# zinc ions: yellow spheres
show spheres, zn1 or zn2
color 0xFFD600, zn1 or zn2
set sphere_scale, 0.38, zn1 or zn2
set sphere_transparency, 0.0, zn1 or zn2

# LxxLL peptide: green cartoon (positive control)
show cartoon, pep
color 0x2E9E5B, pep

# docked ligand pose: purple ball-and-stick
show sticks, lig
show spheres, lig
color 0x6A2E9E, lig
set stick_radius, 0.14, lig
set sphere_scale, 0.28, lig

# frame: diagonal view of pocket + peptide + C-terminal zinc finger
orient pep or lig or zn2
turn y, 45
turn z, 40
zoom pep or lig or zn2, -4
set ray_trace_mode, 1
set antialias, 2
ray 1470, 1180
png /tmp/toc_pymol.png, dpi=300
