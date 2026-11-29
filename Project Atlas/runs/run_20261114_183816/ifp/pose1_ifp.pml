reinitialize
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/prepared/1HSG_clean.pdb, protein
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/ligand_pose1.sdf, ligand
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
distance hydrophobic_PHE53_1, ligand and index 22, protein and index 828
color grey50, hydrophobic_PHE53_1
distance hydrophobic_PHE53_2, ligand and index 22, protein and index 830
color grey50, hydrophobic_PHE53_2
distance hydrophobic_PHE53_3, ligand and index 26, protein and index 824
color grey50, hydrophobic_PHE53_3
distance hydrophobic_PHE53_4, ligand and index 26, protein and index 828
color grey50, hydrophobic_PHE53_4
distance hydrophobic_PHE53_5, ligand and index 26, protein and index 830
color grey50, hydrophobic_PHE53_5
distance hydrophobic_PHE53_6, ligand and index 27, protein and index 828
color grey50, hydrophobic_PHE53_6
distance hydrophobic_PHE53_7, ligand and index 27, protein and index 830
color grey50, hydrophobic_PHE53_7
distance hydrophobic_PHE53_8, ligand and index 48, protein and index 826
color grey50, hydrophobic_PHE53_8
distance hydrophobic_PHE53_9, ligand and index 48, protein and index 830
color grey50, hydrophobic_PHE53_9
distance hydrophobic_PHE53_10, ligand and index 49, protein and index 826
color grey50, hydrophobic_PHE53_10
distance hydrophobic_PHE53_11, ligand and index 49, protein and index 830
color grey50, hydrophobic_PHE53_11
distance hydrophobic_PHE53_12, ligand and index 50, protein and index 826
color grey50, hydrophobic_PHE53_12
distance hydrophobic_PHE53_13, ligand and index 50, protein and index 830
color grey50, hydrophobic_PHE53_13
distance hydrophobic_PHE53_14, ligand and index 51, protein and index 830
color grey50, hydrophobic_PHE53_14
pseudoatom lp_15, pos=[-1.825,24.865,7.376]
pseudoatom pp_15, pos=[1.526,21.932,8.348]
distance pi_PHE53_15, lp_15, pp_15
color violet, pi_PHE53_15
pseudoatom lp_16, pos=[7.827,24.776,4.837]
pseudoatom pp_16, pos=[6.723,23.689,6.900]
distance hbond_GLY48_16, lp_16, pp_16
color blue, hbond_GLY48_16
pseudoatom lp_17, pos=[5.811,26.335,7.319]
pseudoatom pp_17, pos=[4.544,24.468,8.380]
distance hbond_GLY48_17, lp_17, pp_17
color blue, hbond_GLY48_17
pseudoatom lp_18, pos=[7.735,27.064,3.344]
pseudoatom pp_18, pos=[6.211,28.389,2.148]
distance hbond_ARG8_18, lp_18, pp_18
color blue, hbond_ARG8_18
distance hydrophobic_ASP29_19, ligand and index 28, protein and index 458
color grey50, hydrophobic_ASP29_19
group hydrophobic, hydrophobic_PHE53_1 hydrophobic_PHE53_2 hydrophobic_PHE53_3 hydrophobic_PHE53_4 hydrophobic_PHE53_5 hydrophobic_PHE53_6 hydrophobic_PHE53_7 hydrophobic_PHE53_8 hydrophobic_PHE53_9 hydrophobic_PHE53_10 hydrophobic_PHE53_11 hydrophobic_PHE53_12 hydrophobic_PHE53_13 hydrophobic_PHE53_14 hydrophobic_ASP29_19
group pi, pi_PHE53_15
group hbond, hbond_GLY48_16 hbond_GLY48_17 hbond_ARG8_18
label (chain B and resi 8 and name CA), "ARG8 [hbond]"
set label_size, 16
set label_color, yellow
label (chain B and resi 25 and name CA), "ASP25"
set label_size, 16
set label_color, yellow
label (chain A and resi 28 and name CA), "ALA28"
set label_size, 16
set label_color, yellow
label (chain A and resi 29 and name CA), "ASP29 [hydrophobic]"
set label_size, 16
set label_color, yellow
label (chain A and resi 45 and name CA), "LYS45"
set label_size, 16
set label_color, yellow
label (chain A and resi 46 and name CA), "MET46"
set label_size, 16
set label_color, yellow
label (chain A and resi 47 and name CA), "ILE47"
set label_size, 16
set label_color, yellow
label (chain A and resi 48 and name CA), "GLY48 [hbond]"
set label_size, 16
set label_color, yellow
label (chain A and resi 49 and name CA), "GLY49"
set label_size, 16
set label_color, yellow
label (chain A and resi 53 and name CA), "PHE53 [hydrophobic,pi]"
set label_size, 16
set label_color, yellow
label (chain B and resi 81 and name CA), "PRO81"
set label_size, 16
set label_color, yellow
show spheres, lp_* or pp_*
set sphere_scale, 0.15
show dashes
enable *
bg_color white
orient ligand
zoom ligand, 10
save /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/pose1_ifp.pse, format=pse
quit
