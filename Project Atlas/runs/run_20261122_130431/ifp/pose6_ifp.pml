reinitialize
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/prepared/1HSG_clean.pdb, protein
load /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/ligand_pose6.sdf, ligand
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
pseudoatom lp_1, pos=[7.572,25.761,5.501]
pseudoatom pp_1, pos=[6.723,23.689,6.900]
distance hbond_GLY48_1, lp_1, pp_1
color blue, hbond_GLY48_1
distance hydrophobic_ASP29_2, ligand and index 29, protein and index 458
color grey50, hydrophobic_ASP29_2
pseudoatom lp_3, pos=[8.807,28.175,5.180]
pseudoatom pp_3, pos=[9.986,30.048,5.582]
distance hbond_ASP29_3, lp_3, pp_3
color blue, hbond_ASP29_3
distance hydrophobic_PHE53_4, ligand and index 22, protein and index 826
color grey50, hydrophobic_PHE53_4
distance hydrophobic_PHE53_5, ligand and index 22, protein and index 830
color grey50, hydrophobic_PHE53_5
distance hydrophobic_PHE53_6, ligand and index 26, protein and index 822
color grey50, hydrophobic_PHE53_6
distance hydrophobic_PHE53_7, ligand and index 26, protein and index 826
color grey50, hydrophobic_PHE53_7
distance hydrophobic_PHE53_8, ligand and index 27, protein and index 822
color grey50, hydrophobic_PHE53_8
distance hydrophobic_PHE53_9, ligand and index 27, protein and index 826
color grey50, hydrophobic_PHE53_9
pseudoatom lp_10, pos=[2.588,19.332,3.938]
pseudoatom pp_10, pos=[1.526,21.932,8.348]
distance pi_PHE53_10, lp_10, pp_10
color violet, pi_PHE53_10
distance hydrophobic_ILE50_11, ligand and index 48, protein and index 2349
color grey50, hydrophobic_ILE50_11
distance hydrophobic_ILE50_12, ligand and index 48, protein and index 2351
color grey50, hydrophobic_ILE50_12
distance hydrophobic_ILE50_13, ligand and index 49, protein and index 2351
color grey50, hydrophobic_ILE50_13
distance hydrophobic_ILE47_14, ligand and index 45, protein and index 752
color grey50, hydrophobic_ILE47_14
distance hydrophobic_ILE47_15, ligand and index 46, protein and index 752
color grey50, hydrophobic_ILE47_15
distance hydrophobic_ILE47_16, ligand and index 47, protein and index 752
color grey50, hydrophobic_ILE47_16
distance hydrophobic_ILE47_17, ligand and index 47, protein and index 754
color grey50, hydrophobic_ILE47_17
distance hydrophobic_ASP30_18, ligand and index 51, protein and index 470
color grey50, hydrophobic_ASP30_18
group hbond, hbond_GLY48_1 hbond_ASP29_3
group hydrophobic, hydrophobic_ASP29_2 hydrophobic_PHE53_4 hydrophobic_PHE53_5 hydrophobic_PHE53_6 hydrophobic_PHE53_7 hydrophobic_PHE53_8 hydrophobic_PHE53_9 hydrophobic_ILE50_11 hydrophobic_ILE50_12 hydrophobic_ILE50_13 hydrophobic_ILE47_14 hydrophobic_ILE47_15 hydrophobic_ILE47_16 hydrophobic_ILE47_17 hydrophobic_ASP30_18
group pi, pi_PHE53_10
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
label (chain A and resi 52 and name CA), "GLY52"
set label_size, 16
set label_color, darkblue
label (chain A and resi 53 and name CA), "PHE53 [hydrophobic,pi]"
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
save /home/vr/Documents/PROJECT'S/Project Atlas/runs/run_20261122_130431/ifp/pose6_ifp.pse, format=pse
quit
