reinitialize
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/prepared/1HSG_clean.pdb, protein
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/ligand_pose2.sdf, ligand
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
distance hydrophobic_ILE47_1, ligand and index 28, protein and index 752
color grey50, hydrophobic_ILE47_1
distance hydrophobic_ILE47_2, ligand and index 46, protein and index 752
color grey50, hydrophobic_ILE47_2
distance hydrophobic_ILE47_3, ligand and index 47, protein and index 752
color grey50, hydrophobic_ILE47_3
distance hydrophobic_ILE47_4, ligand and index 47, protein and index 754
color grey50, hydrophobic_ILE47_4
distance hydrophobic_ILE47_5, ligand and index 48, protein and index 754
color grey50, hydrophobic_ILE47_5
distance hydrophobic_ASP30_6, ligand and index 45, protein and index 470
color grey50, hydrophobic_ASP30_6
distance hydrophobic_ILE50_7, ligand and index 48, protein and index 2349
color grey50, hydrophobic_ILE50_7
distance hydrophobic_ILE50_8, ligand and index 48, protein and index 2351
color grey50, hydrophobic_ILE50_8
distance hydrophobic_ILE50_9, ligand and index 49, protein and index 2349
color grey50, hydrophobic_ILE50_9
distance hydrophobic_ILE50_10, ligand and index 49, protein and index 2351
color grey50, hydrophobic_ILE50_10
pseudoatom lp_11, pos=[7.019,26.171,2.927]
pseudoatom pp_11, pos=[6.211,28.389,2.148]
distance hbond_ARG8_11, lp_11, pp_11
color blue, hbond_ARG8_11
distance hydrophobic_ASP29_12, ligand and index 29, protein and index 458
color grey50, hydrophobic_ASP29_12
distance hydrophobic_ASP29_13, ligand and index 45, protein and index 458
color grey50, hydrophobic_ASP29_13
distance hydrophobic_ILE50_14, ligand and index 39, protein and index 787
color grey50, hydrophobic_ILE50_14
group hydrophobic, hydrophobic_ILE47_1 hydrophobic_ILE47_2 hydrophobic_ILE47_3 hydrophobic_ILE47_4 hydrophobic_ILE47_5 hydrophobic_ASP30_6 hydrophobic_ILE50_7 hydrophobic_ILE50_8 hydrophobic_ILE50_9 hydrophobic_ILE50_10 hydrophobic_ASP29_12 hydrophobic_ASP29_13 hydrophobic_ILE50_14
group hbond, hbond_ARG8_11
label (chain B and resi 8 and name CA), "ARG8 [hbond]"
set label_size, 16
set label_color, yellow
label (chain A and resi 27 and name CA), "GLY27"
set label_size, 16
set label_color, yellow
label (chain A and resi 28 and name CA), "ALA28"
set label_size, 16
set label_color, yellow
label (chain A and resi 29 and name CA), "ASP29 [hydrophobic]"
set label_size, 16
set label_color, yellow
label (chain A and resi 30 and name CA), "ASP30 [hydrophobic]"
set label_size, 16
set label_color, yellow
label (chain A and resi 32 and name CA), "VAL32"
set label_size, 16
set label_color, yellow
label (chain A and resi 47 and name CA), "ILE47 [hydrophobic]"
set label_size, 16
set label_color, yellow
label (chain A and resi 48 and name CA), "GLY48"
set label_size, 16
set label_color, yellow
label (chain A and resi 49 and name CA), "GLY49"
set label_size, 16
set label_color, yellow
label (chain B and resi 50 and name CA), "ILE50 [hydrophobic]"
set label_size, 16
set label_color, yellow
label (chain A and resi 50 and name CA), "ILE50 [hydrophobic]"
set label_size, 16
set label_color, yellow
label (chain A and resi 53 and name CA), "PHE53"
set label_size, 16
set label_color, yellow
label (chain B and resi 82 and name CA), "VAL82"
set label_size, 16
set label_color, yellow
show spheres, lp_* or pp_*
set sphere_scale, 0.15
show dashes
enable *
bg_color white
orient ligand
zoom ligand, 10
save /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/pose2_ifp.pse, format=pse
quit
