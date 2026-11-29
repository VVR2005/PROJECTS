reinitialize
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/prepared/1HSG_clean.pdb, protein
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/ligand_pose3.sdf, ligand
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
pseudoatom lp_1, pos=[13.892,25.556,6.429]
pseudoatom pp_1, pos=[15.762,26.696,6.882]
distance hbond_ASP25_1, lp_1, pp_1
color blue, hbond_ASP25_1
pseudoatom lp_2, pos=[9.952,27.179,5.606]
pseudoatom pp_2, pos=[9.986,30.048,5.582]
distance hbond_ASP29_2, lp_2, pp_2
color blue, hbond_ASP29_2
distance hydrophobic_ILE50_3, ligand and index 45, protein and index 787
color grey50, hydrophobic_ILE50_3
distance hydrophobic_ILE50_4, ligand and index 46, protein and index 787
color grey50, hydrophobic_ILE50_4
distance hydrophobic_ILE50_5, ligand and index 50, protein and index 787
color grey50, hydrophobic_ILE50_5
distance hydrophobic_ILE50_6, ligand and index 51, protein and index 785
color grey50, hydrophobic_ILE50_6
distance hydrophobic_ILE50_7, ligand and index 51, protein and index 787
color grey50, hydrophobic_ILE50_7
pseudoatom lp_8, pos=[11.148,25.209,3.684]
pseudoatom pp_8, pos=[11.832,28.015,3.171]
distance hbond_GLY27_8, lp_8, pp_8
color blue, hbond_GLY27_8
distance hydrophobic_ILE47_9, ligand and index 49, protein and index 2316
color grey50, hydrophobic_ILE47_9
distance hydrophobic_ILE47_10, ligand and index 49, protein and index 2318
color grey50, hydrophobic_ILE47_10
distance hydrophobic_ILE47_11, ligand and index 50, protein and index 2318
color grey50, hydrophobic_ILE47_11
group hbond, hbond_ASP25_1 hbond_ASP29_2 hbond_GLY27_8
group hydrophobic, hydrophobic_ILE50_3 hydrophobic_ILE50_4 hydrophobic_ILE50_5 hydrophobic_ILE50_6 hydrophobic_ILE50_7 hydrophobic_ILE47_9 hydrophobic_ILE47_10 hydrophobic_ILE47_11
label (chain A and resi 8 and name CA), "ARG8"
set label_size, 16
set label_color, darkblue
label (chain B and resi 8 and name CA), "ARG8"
set label_size, 16
set label_color, darkblue
label (chain A and resi 25 and name CA), "ASP25 [hbond]"
set label_size, 16
set label_color, darkblue
label (chain B and resi 25 and name CA), "ASP25"
set label_size, 16
set label_color, darkblue
label (chain A and resi 27 and name CA), "GLY27 [hbond]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 28 and name CA), "ALA28"
set label_size, 16
set label_color, darkblue
label (chain B and resi 28 and name CA), "ALA28"
set label_size, 16
set label_color, darkblue
label (chain A and resi 29 and name CA), "ASP29 [hbond]"
set label_size, 16
set label_color, darkblue
label (chain B and resi 47 and name CA), "ILE47 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 48 and name CA), "GLY48"
set label_size, 16
set label_color, darkblue
label (chain B and resi 49 and name CA), "GLY49"
set label_size, 16
set label_color, darkblue
label (chain A and resi 49 and name CA), "GLY49"
set label_size, 16
set label_color, darkblue
label (chain B and resi 50 and name CA), "ILE50"
set label_size, 16
set label_color, darkblue
label (chain A and resi 50 and name CA), "ILE50 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain B and resi 81 and name CA), "PRO81"
set label_size, 16
set label_color, darkblue
label (chain A and resi 81 and name CA), "PRO81"
set label_size, 16
set label_color, darkblue
label (chain A and resi 82 and name CA), "VAL82"
set label_size, 16
set label_color, darkblue
label (chain A and resi 84 and name CA), "ILE84"
set label_size, 16
set label_color, darkblue
label (chain B and resi 84 and name CA), "ILE84"
set label_size, 16
set label_color, darkblue
show spheres, lp_* or pp_*
set sphere_scale, 0.15
show dashes
enable *
bg_color white
orient ligand
zoom ligand, 10
save /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/pose3_ifp.pse, format=pse
quit
