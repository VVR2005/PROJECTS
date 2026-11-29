reinitialize
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/prepared/1HSG_clean.pdb, protein
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/ligand_pose8.sdf, ligand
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
pseudoatom lp_1, pos=[7.633,25.504,5.709]
pseudoatom pp_1, pos=[6.723,23.689,6.900]
distance hbond_GLY48_1, lp_1, pp_1
color blue, hbond_GLY48_1
distance hydrophobic_ASP29_2, ligand and index 29, protein and index 458
color grey50, hydrophobic_ASP29_2
distance hydrophobic_ASP29_3, ligand and index 45, protein and index 458
color grey50, hydrophobic_ASP29_3
pseudoatom lp_4, pos=[9.012,27.664,4.767]
pseudoatom pp_4, pos=[9.986,30.048,5.582]
distance hbond_ASP29_4, lp_4, pp_4
color blue, hbond_ASP29_4
distance hydrophobic_ILE50_5, ligand and index 38, protein and index 785
color grey50, hydrophobic_ILE50_5
distance hydrophobic_ILE50_6, ligand and index 38, protein and index 787
color grey50, hydrophobic_ILE50_6
distance hydrophobic_ILE50_7, ligand and index 39, protein and index 785
color grey50, hydrophobic_ILE50_7
distance hydrophobic_ILE50_8, ligand and index 39, protein and index 787
color grey50, hydrophobic_ILE50_8
distance hydrophobic_ILE50_9, ligand and index 40, protein and index 2351
color grey50, hydrophobic_ILE50_9
distance hydrophobic_ILE50_10, ligand and index 48, protein and index 2349
color grey50, hydrophobic_ILE50_10
distance hydrophobic_ILE50_11, ligand and index 48, protein and index 2351
color grey50, hydrophobic_ILE50_11
distance hydrophobic_ILE50_12, ligand and index 49, protein and index 2349
color grey50, hydrophobic_ILE50_12
distance hydrophobic_ILE50_13, ligand and index 49, protein and index 2351
color grey50, hydrophobic_ILE50_13
pseudoatom lp_14, pos=[7.384,22.844,4.405]
pseudoatom pp_14, pos=[7.177,20.197,5.583]
distance hbond_GLY49_14, lp_14, pp_14
color blue, hbond_GLY49_14
distance hydrophobic_ILE47_15, ligand and index 45, protein and index 752
color grey50, hydrophobic_ILE47_15
distance hydrophobic_ILE47_16, ligand and index 46, protein and index 752
color grey50, hydrophobic_ILE47_16
distance hydrophobic_ILE47_17, ligand and index 47, protein and index 752
color grey50, hydrophobic_ILE47_17
distance hydrophobic_ILE47_18, ligand and index 47, protein and index 754
color grey50, hydrophobic_ILE47_18
distance hydrophobic_ILE47_19, ligand and index 48, protein and index 754
color grey50, hydrophobic_ILE47_19
distance hydrophobic_ASP30_20, ligand and index 45, protein and index 470
color grey50, hydrophobic_ASP30_20
group hbond, hbond_GLY48_1 hbond_ASP29_4 hbond_GLY49_14
group hydrophobic, hydrophobic_ASP29_2 hydrophobic_ASP29_3 hydrophobic_ILE50_5 hydrophobic_ILE50_6 hydrophobic_ILE50_7 hydrophobic_ILE50_8 hydrophobic_ILE50_9 hydrophobic_ILE50_10 hydrophobic_ILE50_11 hydrophobic_ILE50_12 hydrophobic_ILE50_13 hydrophobic_ILE47_15 hydrophobic_ILE47_16 hydrophobic_ILE47_17 hydrophobic_ILE47_18 hydrophobic_ILE47_19 hydrophobic_ASP30_20
label (chain B and resi 8 and name CA), "ARG8"
set label_size, 16
set label_color, darkblue
label (chain A and resi 28 and name CA), "ALA28"
set label_size, 16
set label_color, darkblue
label (chain A and resi 29 and name CA), "ASP29 [hbond,hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 30 and name CA), "ASP30 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 32 and name CA), "VAL32"
set label_size, 16
set label_color, darkblue
label (chain A and resi 47 and name CA), "ILE47 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 48 and name CA), "GLY48 [hbond]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 49 and name CA), "GLY49 [hbond]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 50 and name CA), "ILE50 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain B and resi 50 and name CA), "ILE50 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 53 and name CA), "PHE53"
set label_size, 16
set label_color, darkblue
label (chain B and resi 81 and name CA), "PRO81"
set label_size, 16
set label_color, darkblue
show spheres, lp_* or pp_*
set sphere_scale, 0.15
show dashes
enable *
bg_color white
orient ligand
zoom ligand, 10
save /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/pose8_ifp.pse, format=pse
quit
