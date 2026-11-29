reinitialize
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/prepared/1HSG_clean.pdb, protein
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/ligand_pose8.sdf, ligand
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
pseudoatom lp_1, pos=[33.547,38.679,3.674]
pseudoatom pp_1, pos=[31.193,37.423,3.353]
distance hbond_GLN2_1, lp_1, pp_1
color blue, hbond_GLN2_1
distance hydrophobic_ASN98_2, ligand and index 41, protein and index 3100
color grey50, hydrophobic_ASN98_2
distance hydrophobic_ASN98_3, ligand and index 45, protein and index 1536
color grey50, hydrophobic_ASN98_3
distance hydrophobic_ASN98_4, ligand and index 46, protein and index 1536
color grey50, hydrophobic_ASN98_4
distance hydrophobic_ASN98_5, ligand and index 47, protein and index 1536
color grey50, hydrophobic_ASN98_5
distance hydrophobic_ASN98_6, ligand and index 48, protein and index 1536
color grey50, hydrophobic_ASN98_6
distance hydrophobic_ASN98_7, ligand and index 49, protein and index 1536
color grey50, hydrophobic_ASN98_7
distance hydrophobic_ASN98_8, ligand and index 50, protein and index 1536
color grey50, hydrophobic_ASN98_8
distance hydrophobic_ASN98_9, ligand and index 51, protein and index 1536
color grey50, hydrophobic_ASN98_9
pseudoatom lp_10, pos=[26.266,41.437,-4.573]
pseudoatom pp_10, pos=[24.812,39.605,-4.809]
distance hbond_ASN98_10, lp_10, pp_10
color blue, hbond_ASN98_10
group hbond, hbond_GLN2_1 hbond_ASN98_10
group hydrophobic, hydrophobic_ASN98_2 hydrophobic_ASN98_3 hydrophobic_ASN98_4 hydrophobic_ASN98_5 hydrophobic_ASN98_6 hydrophobic_ASN98_7 hydrophobic_ASN98_8 hydrophobic_ASN98_9
label (chain B and resi 2 and name CA), "GLN2"
set label_size, 16
set label_color, yellow
label (chain A and resi 2 and name CA), "GLN2 [hbond]"
set label_size, 16
set label_color, yellow
label (chain A and resi 96 and name CA), "THR96"
set label_size, 16
set label_color, yellow
label (chain B and resi 98 and name CA), "ASN98 [hydrophobic]"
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
save /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/pose8_ifp.pse, format=pse
quit
