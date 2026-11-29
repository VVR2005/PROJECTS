reinitialize
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/prepared/1HSG_clean.pdb, protein
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/ligand_pose7.sdf, ligand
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
distance hydrophobic_VAL32_1, ligand and index 48, protein and index 496
color grey50, hydrophobic_VAL32_1
pseudoatom lp_2, pos=[11.704,21.346,6.910]
pseudoatom pp_2, pos=[9.799,19.822,6.422]
distance hbond_ILE50_2, lp_2, pp_2
color blue, hbond_ILE50_2
distance hydrophobic_ILE50_3, ligand and index 28, protein and index 2351
color grey50, hydrophobic_ILE50_3
distance hydrophobic_ILE50_4, ligand and index 29, protein and index 2349
color grey50, hydrophobic_ILE50_4
distance hydrophobic_ILE50_5, ligand and index 29, protein and index 2351
color grey50, hydrophobic_ILE50_5
distance hydrophobic_ILE50_6, ligand and index 45, protein and index 2351
color grey50, hydrophobic_ILE50_6
distance hydrophobic_ILE50_7, ligand and index 46, protein and index 2351
color grey50, hydrophobic_ILE50_7
distance hydrophobic_ILE50_8, ligand and index 47, protein and index 2351
color grey50, hydrophobic_ILE50_8
distance hydrophobic_ILE50_9, ligand and index 48, protein and index 2351
color grey50, hydrophobic_ILE50_9
pseudoatom lp_10, pos=[11.704,21.346,6.910]
pseudoatom pp_10, pos=[12.040,19.942,9.126]
distance hbond_ILE50_10, lp_10, pp_10
color blue, hbond_ILE50_10
distance hydrophobic_ILE84_11, ligand and index 47, protein and index 1314
color grey50, hydrophobic_ILE84_11
distance hydrophobic_ILE84_12, ligand and index 47, protein and index 1316
color grey50, hydrophobic_ILE84_12
distance hydrophobic_ILE47_13, ligand and index 22, protein and index 2316
color grey50, hydrophobic_ILE47_13
group hydrophobic, hydrophobic_VAL32_1 hydrophobic_ILE50_3 hydrophobic_ILE50_4 hydrophobic_ILE50_5 hydrophobic_ILE50_6 hydrophobic_ILE50_7 hydrophobic_ILE50_8 hydrophobic_ILE50_9 hydrophobic_ILE84_11 hydrophobic_ILE84_12 hydrophobic_ILE47_13
group hbond, hbond_ILE50_2 hbond_ILE50_10
label (chain A and resi 8 and name CA), "ARG8"
set label_size, 16
set label_color, darkblue
label (chain B and resi 25 and name CA), "ASP25"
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
label (chain B and resi 29 and name CA), "ASP29"
set label_size, 16
set label_color, darkblue
label (chain B and resi 30 and name CA), "ASP30"
set label_size, 16
set label_color, darkblue
label (chain B and resi 32 and name CA), "VAL32"
set label_size, 16
set label_color, darkblue
label (chain A and resi 32 and name CA), "VAL32 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain B and resi 47 and name CA), "ILE47 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain B and resi 48 and name CA), "GLY48"
set label_size, 16
set label_color, darkblue
label (chain B and resi 49 and name CA), "GLY49"
set label_size, 16
set label_color, darkblue
label (chain B and resi 50 and name CA), "ILE50 [hbond,hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 50 and name CA), "ILE50 [hbond]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 81 and name CA), "PRO81"
set label_size, 16
set label_color, darkblue
label (chain A and resi 82 and name CA), "VAL82"
set label_size, 16
set label_color, darkblue
label (chain B and resi 84 and name CA), "ILE84"
set label_size, 16
set label_color, darkblue
label (chain A and resi 84 and name CA), "ILE84 [hydrophobic]"
set label_size, 16
set label_color, darkblue
show spheres, lp_* or pp_*
set sphere_scale, 0.15
show dashes
enable *
bg_color white
orient ligand
zoom ligand, 10
save /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/pose7_ifp.pse, format=pse
quit
