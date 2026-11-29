reinitialize
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/prepared/1HSG_clean.pdb, protein
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/ligand_pose6.sdf, ligand
hide everything
show cartoon, protein
color grey60, protein
set cartoon_transparency, 0.35, protein
show sticks, ligand
set stick_radius, 0.22
color green, ligand and elem C
color red, ligand and elem O
color blue, ligand and elem N
color white, ligand and elem H
select pocket, byres (protein within 6.0 of ligand)
show sticks, pocket
color grey40, pocket and elem C
set dash_gap, 0.35
set dash_length, 0.4
set dash_radius, 0.06
set dash_width, 1.5
set dash_round_ends, 0
set label_size, 12
set label_color, black
set ray_trace_mode, 1
set antialias, 2
distance hydrophobic_ASN98_1, ligand and index 50, protein and index 1536
color grey50, hydrophobic_ASN98_1
distance hydrophobic_ASN98_2, ligand and index 51, protein and index 1536
color grey50, hydrophobic_ASN98_2
pseudoatom lp_3, pos=[27.237,40.152,-4.052]
pseudoatom pp_3, pos=[24.812,39.605,-4.809]
distance hbond_ASN98_3, lp_3, pp_3
color blue, hbond_ASN98_3
group hydrophobic, hydrophobic_ASN98_1 hydrophobic_ASN98_2
group hbond, hbond_ASN98_3
label (chain B and resi 1 and name CA), "PRO1"
set label_size, 16
set label_color, yellow
label (chain B and resi 2 and name CA), "GLN2"
set label_size, 16
set label_color, yellow
label (chain A and resi 2 and name CA), "GLN2"
set label_size, 16
set label_color, yellow
label (chain A and resi 96 and name CA), "THR96"
set label_size, 16
set label_color, yellow
label (chain A and resi 98 and name CA), "ASN98 [hbond,hydrophobic]"
set label_size, 16
set label_color, yellow
show spheres, lp_* or pp_*
set sphere_scale, 0.15
show dashes
enable *
bg_color white
orient ligand
zoom ligand, 10
save /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/pose6_ifp.pse, format=pse
quit
