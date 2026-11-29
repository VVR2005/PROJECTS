reinitialize
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/prepared/1HSG_clean.pdb, protein
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/ligand_pose10.sdf, ligand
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
pseudoatom lp_1, pos=[7.559,25.758,5.587]
pseudoatom pp_1, pos=[6.723,23.689,6.900]
distance hbond_GLY48_1, lp_1, pp_1
color blue, hbond_GLY48_1
pseudoatom lp_2, pos=[7.787,23.501,4.790]
pseudoatom pp_2, pos=[6.723,23.689,6.900]
distance hbond_GLY48_2, lp_2, pp_2
color blue, hbond_GLY48_2
distance hydrophobic_ASP29_3, ligand and index 29, protein and index 458
color grey50, hydrophobic_ASP29_3
pseudoatom lp_4, pos=[8.828,28.153,5.253]
pseudoatom pp_4, pos=[9.986,30.048,5.582]
distance hbond_ASP29_4, lp_4, pp_4
color blue, hbond_ASP29_4
distance hydrophobic_ILE50_5, ligand and index 49, protein and index 2351
color grey50, hydrophobic_ILE50_5
distance hydrophobic_ILE50_6, ligand and index 50, protein and index 2349
color grey50, hydrophobic_ILE50_6
distance hydrophobic_ILE50_7, ligand and index 50, protein and index 2351
color grey50, hydrophobic_ILE50_7
distance hydrophobic_ILE47_8, ligand and index 45, protein and index 752
color grey50, hydrophobic_ILE47_8
distance hydrophobic_ILE47_9, ligand and index 46, protein and index 752
color grey50, hydrophobic_ILE47_9
distance hydrophobic_ILE47_10, ligand and index 51, protein and index 752
color grey50, hydrophobic_ILE47_10
distance hydrophobic_ILE47_11, ligand and index 51, protein and index 754
color grey50, hydrophobic_ILE47_11
distance hydrophobic_ASP30_12, ligand and index 47, protein and index 470
color grey50, hydrophobic_ASP30_12
group hbond, hbond_GLY48_1 hbond_GLY48_2 hbond_ASP29_4
group hydrophobic, hydrophobic_ASP29_3 hydrophobic_ILE50_5 hydrophobic_ILE50_6 hydrophobic_ILE50_7 hydrophobic_ILE47_8 hydrophobic_ILE47_9 hydrophobic_ILE47_10 hydrophobic_ILE47_11 hydrophobic_ASP30_12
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
label (chain A and resi 49 and name CA), "GLY49"
set label_size, 16
set label_color, darkblue
label (chain B and resi 50 and name CA), "ILE50 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 53 and name CA), "PHE53"
set label_size, 16
set label_color, darkblue
show spheres, lp_* or pp_*
set sphere_scale, 0.15
show dashes
enable *
bg_color white
orient ligand
zoom ligand, 10
save /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/pose10_ifp.pse, format=pse
quit
