reinitialize
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/prepared/1HSG_clean.pdb, protein
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/ligand_pose1.sdf, ligand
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
pseudoatom lp_1, pos=[7.877,23.831,4.672]
pseudoatom pp_1, pos=[6.723,23.689,6.900]
distance hbond_GLY48_1, lp_1, pp_1
color blue, hbond_GLY48_1
pseudoatom lp_2, pos=[6.744,26.216,3.415]
pseudoatom pp_2, pos=[6.020,28.210,2.065]
distance hbond_ARG8_2, lp_2, pp_2
color blue, hbond_ARG8_2
distance hydrophobic_ILE50_3, ligand and index 28, protein and index 785
color grey50, hydrophobic_ILE50_3
distance hydrophobic_ILE50_4, ligand and index 28, protein and index 787
color grey50, hydrophobic_ILE50_4
distance hydrophobic_PHE53_5, ligand and index 40, protein and index 826
color grey50, hydrophobic_PHE53_5
distance hydrophobic_PHE53_6, ligand and index 40, protein and index 830
color grey50, hydrophobic_PHE53_6
distance hydrophobic_ILE50_7, ligand and index 46, protein and index 2351
color grey50, hydrophobic_ILE50_7
distance hydrophobic_ILE50_8, ligand and index 47, protein and index 2351
color grey50, hydrophobic_ILE50_8
distance hydrophobic_ILE50_9, ligand and index 48, protein and index 2351
color grey50, hydrophobic_ILE50_9
distance hydrophobic_ILE50_10, ligand and index 49, protein and index 2349
color grey50, hydrophobic_ILE50_10
distance hydrophobic_ILE50_11, ligand and index 49, protein and index 2351
color grey50, hydrophobic_ILE50_11
distance hydrophobic_ILE50_12, ligand and index 50, protein and index 2349
color grey50, hydrophobic_ILE50_12
distance hydrophobic_ILE50_13, ligand and index 50, protein and index 2351
color grey50, hydrophobic_ILE50_13
distance hydrophobic_ILE50_14, ligand and index 51, protein and index 2349
color grey50, hydrophobic_ILE50_14
distance hydrophobic_ILE50_15, ligand and index 51, protein and index 2351
color grey50, hydrophobic_ILE50_15
group hbond, hbond_GLY48_1 hbond_ARG8_2
group hydrophobic, hydrophobic_ILE50_3 hydrophobic_ILE50_4 hydrophobic_PHE53_5 hydrophobic_PHE53_6 hydrophobic_ILE50_7 hydrophobic_ILE50_8 hydrophobic_ILE50_9 hydrophobic_ILE50_10 hydrophobic_ILE50_11 hydrophobic_ILE50_12 hydrophobic_ILE50_13 hydrophobic_ILE50_14 hydrophobic_ILE50_15
label (chain B and resi 8 and name CA), "ARG8 [hbond]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 8 and name CA), "ARG8"
set label_size, 16
set label_color, darkblue
label (chain B and resi 25 and name CA), "ASP25"
set label_size, 16
set label_color, darkblue
label (chain A and resi 25 and name CA), "ASP25"
set label_size, 16
set label_color, darkblue
label (chain A and resi 28 and name CA), "ALA28"
set label_size, 16
set label_color, darkblue
label (chain B and resi 28 and name CA), "ALA28"
set label_size, 16
set label_color, darkblue
label (chain B and resi 30 and name CA), "ASP30"
set label_size, 16
set label_color, darkblue
label (chain A and resi 32 and name CA), "VAL32"
set label_size, 16
set label_color, darkblue
label (chain B and resi 47 and name CA), "ILE47"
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
label (chain A and resi 53 and name CA), "PHE53 [hydrophobic]"
set label_size, 16
set label_color, darkblue
label (chain A and resi 81 and name CA), "PRO81"
set label_size, 16
set label_color, darkblue
label (chain A and resi 82 and name CA), "VAL82"
set label_size, 16
set label_color, darkblue
show spheres, lp_* or pp_*
set sphere_scale, 0.15
show dashes
enable *
bg_color white
orient ligand
zoom ligand, 10
save /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/pose1_ifp.pse, format=pse
quit
