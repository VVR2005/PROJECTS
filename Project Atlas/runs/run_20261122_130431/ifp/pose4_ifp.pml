reinitialize
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/prepared/1HSG_clean.pdb, protein
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/ligand_pose4.sdf, ligand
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
pseudoatom lp_1, pos=[8.230,24.345,8.850]
pseudoatom pp_1, pos=[6.723,23.689,6.900]
distance hbond_GLY48_1, lp_1, pp_1
color blue, hbond_GLY48_1
distance hydrophobic_ASP29_2, ligand and index 38, protein and index 458
color grey50, hydrophobic_ASP29_2
distance hydrophobic_ASP29_3, ligand and index 39, protein and index 458
color grey50, hydrophobic_ASP29_3
distance hydrophobic_ASP29_4, ligand and index 40, protein and index 458
color grey50, hydrophobic_ASP29_4
distance hydrophobic_ILE50_5, ligand and index 28, protein and index 785
color grey50, hydrophobic_ILE50_5
distance hydrophobic_ILE50_6, ligand and index 45, protein and index 785
color grey50, hydrophobic_ILE50_6
distance hydrophobic_ILE50_7, ligand and index 45, protein and index 787
color grey50, hydrophobic_ILE50_7
distance hydrophobic_ILE50_8, ligand and index 28, protein and index 2349
color grey50, hydrophobic_ILE50_8
distance hydrophobic_ILE50_9, ligand and index 28, protein and index 2351
color grey50, hydrophobic_ILE50_9
distance hydrophobic_VAL82_10, ligand and index 27, protein and index 1284
color grey50, hydrophobic_VAL82_10
distance hydrophobic_ILE47_11, ligand and index 37, protein and index 752
color grey50, hydrophobic_ILE47_11
distance hydrophobic_ILE47_12, ligand and index 38, protein and index 752
color grey50, hydrophobic_ILE47_12
pseudoatom lp_13, pos=[19.064,17.314,9.713]
pseudoatom pp_13, pos=[21.277,18.581,8.838]
distance hbond_ARG8_13, lp_13, pp_13
color blue, hbond_ARG8_13
pseudoatom lp_14, pos=[18.848,18.448,10.510]
pseudoatom pp_14, pos=[22.376,20.074,10.370]
distance pication_ARG8_14, lp_14, pp_14
color orange, pication_ARG8_14
pseudoatom lp_15, pos=[18.848,18.448,10.510]
pseudoatom pp_15, pos=[21.776,18.789,8.589]
distance pication_ARG8_15, lp_15, pp_15
color orange, pication_ARG8_15
distance hydrophobic_ASP30_16, ligand and index 38, protein and index 470
color grey50, hydrophobic_ASP30_16
group hbond, hbond_GLY48_1 hbond_ARG8_13
group hydrophobic, hydrophobic_ASP29_2 hydrophobic_ASP29_3 hydrophobic_ASP29_4 hydrophobic_ILE50_5 hydrophobic_ILE50_6 hydrophobic_ILE50_7 hydrophobic_ILE50_8 hydrophobic_ILE50_9 hydrophobic_VAL82_10 hydrophobic_ILE47_11 hydrophobic_ILE47_12 hydrophobic_ASP30_16
group pication, pication_ARG8_14 pication_ARG8_15
label (chain A and resi 8 and name CA), "ARG8 [hbond,pication]"
set label_size, 16
set label_color, darkblue
label (chain B and resi 27 and name CA), "GLY27"
set label_size, 16
set label_color, darkblue
label (chain A and resi 28 and name CA), "ALA28"
set label_size, 16
set label_color, darkblue
label (chain B and resi 28 and name CA), "ALA28"
set label_size, 16
set label_color, darkblue
label (chain A and resi 29 and name CA), "ASP29 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain B and resi 30 and name CA), "ASP30"
set label_size, 16
set label_color, darkblue
label (chain A and resi 30 and name CA), "ASP30 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain B and resi 47 and name CA), "ILE47"
set label_size, 16
set label_color, darkblue
label (chain A and resi 47 and name CA), "ILE47 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 48 and name CA), "GLY48 [hbond]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 49 and name CA), "GLY49"
set label_size, 16
set label_color, darkblue
label (chain B and resi 49 and name CA), "GLY49"
set label_size, 16
set label_color, darkblue
label (chain B and resi 50 and name CA), "ILE50 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 50 and name CA), "ILE50 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 81 and name CA), "PRO81"
set label_size, 16
set label_color, darkblue
label (chain B and resi 82 and name CA), "VAL82"
set label_size, 16
set label_color, darkblue
label (chain A and resi 82 and name CA), "VAL82 [hydrophobic]"
set label_size, 16
set label_color, darkblue
show spheres, lp_* or pp_*
set sphere_scale, 0.15
show dashes
enable *
bg_color white
orient ligand
zoom ligand, 10
save /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/pose4_ifp.pse, format=pse
quit
