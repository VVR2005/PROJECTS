reinitialize
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/prepared/1HSG_clean.pdb, protein
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/ligand_pose7.sdf, ligand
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
pseudoatom lp_1, pos=[30.542,35.465,-4.252]
pseudoatom pp_1, pos=[32.006,35.518,-2.156]
distance hbond_GLN2_1, lp_1, pp_1
color blue, hbond_GLN2_1
pseudoatom lp_2, pos=[30.289,35.250,-4.605]
pseudoatom pp_2, pos=[28.413,34.830,-3.082]
distance hbond_THR96_2, lp_2, pp_2
color blue, hbond_THR96_2
distance hydrophobic_ASN98_3, ligand and index 47, protein and index 1536
color grey50, hydrophobic_ASN98_3
distance hydrophobic_ASN98_4, ligand and index 48, protein and index 1536
color grey50, hydrophobic_ASN98_4
pseudoatom lp_5, pos=[26.546,41.453,-4.432]
pseudoatom pp_5, pos=[24.812,39.605,-4.809]
distance hbond_ASN98_5, lp_5, pp_5
color blue, hbond_ASN98_5
group hbond, hbond_GLN2_1 hbond_THR96_2 hbond_ASN98_5
group hydrophobic, hydrophobic_ASN98_3 hydrophobic_ASN98_4
label (chain B and resi 2 and name CA), "GLN2"
set label_size, 16
set label_color, yellow
label (chain A and resi 2 and name CA), "GLN2 [hbond]"
set label_size, 16
set label_color, yellow
label (chain B and resi 96 and name CA), "THR96 [hbond]"
set label_size, 16
set label_color, yellow
label (chain B and resi 98 and name CA), "ASN98"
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
save /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/pose7_ifp.pse, format=pse
quit
