reinitialize
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/prepared/1HSG_clean.pdb, protein
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/ligand_pose3.sdf, ligand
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
distance hydrophobic_PHE53_1, ligand and index 38, protein and index 828
color grey50, hydrophobic_PHE53_1
distance hydrophobic_PHE53_2, ligand and index 38, protein and index 830
color grey50, hydrophobic_PHE53_2
distance hydrophobic_PHE53_3, ligand and index 39, protein and index 828
color grey50, hydrophobic_PHE53_3
distance hydrophobic_ILE47_4, ligand and index 37, protein and index 752
color grey50, hydrophobic_ILE47_4
distance hydrophobic_ASP29_5, ligand and index 29, protein and index 458
color grey50, hydrophobic_ASP29_5
distance hydrophobic_ASP29_6, ligand and index 50, protein and index 458
color grey50, hydrophobic_ASP29_6
distance hydrophobic_ASP29_7, ligand and index 51, protein and index 458
color grey50, hydrophobic_ASP29_7
pseudoatom lp_8, pos=[4.534,30.898,5.437]
pseudoatom pp_8, pos=[6.661,30.410,3.833]
distance hbond_ASP29_8, lp_8, pp_8
color blue, hbond_ASP29_8
distance hydrophobic_TRP6_9, ligand and index 26, protein and index 1656
color grey50, hydrophobic_TRP6_9
distance hydrophobic_TRP6_10, ligand and index 26, protein and index 1666
color grey50, hydrophobic_TRP6_10
distance hydrophobic_TRP6_11, ligand and index 27, protein and index 1656
color grey50, hydrophobic_TRP6_11
pseudoatom lp_12, pos=[6.752,34.449,0.021]
pseudoatom pp_12, pos=[9.069,34.575,-1.549]
distance hbond_ARG8_12, lp_12, pp_12
color blue, hbond_ARG8_12
distance hydrophobic_ASN88_13, ligand and index 48, protein and index 1383
color grey50, hydrophobic_ASN88_13
distance hydrophobic_ASN88_14, ligand and index 49, protein and index 1383
color grey50, hydrophobic_ASN88_14
distance hydrophobic_ASN88_15, ligand and index 50, protein and index 1383
color grey50, hydrophobic_ASN88_15
group hydrophobic, hydrophobic_PHE53_1 hydrophobic_PHE53_2 hydrophobic_PHE53_3 hydrophobic_ILE47_4 hydrophobic_ASP29_5 hydrophobic_ASP29_6 hydrophobic_ASP29_7 hydrophobic_TRP6_9 hydrophobic_TRP6_10 hydrophobic_TRP6_11 hydrophobic_ASN88_13 hydrophobic_ASN88_14 hydrophobic_ASN88_15
group hbond, hbond_ASP29_8 hbond_ARG8_12
label (chain B and resi 6 and name CA), "TRP6 [hydrophobic]"
set label_size, 16
set label_color, yellow
label (chain B and resi 8 and name CA), "ARG8 [hbond]"
set label_size, 16
set label_color, yellow
label (chain A and resi 29 and name CA), "ASP29 [hbond,hydrophobic]"
set label_size, 16
set label_color, yellow
label (chain A and resi 47 and name CA), "ILE47 [hydrophobic]"
set label_size, 16
set label_color, yellow
label (chain A and resi 48 and name CA), "GLY48"
set label_size, 16
set label_color, yellow
label (chain A and resi 53 and name CA), "PHE53 [hydrophobic]"
set label_size, 16
set label_color, yellow
label (chain A and resi 87 and name CA), "ARG87"
set label_size, 16
set label_color, yellow
label (chain A and resi 88 and name CA), "ASN88 [hydrophobic]"
set label_size, 16
set label_color, yellow
show spheres, lp_* or pp_*
set sphere_scale, 0.15
show dashes
enable *
bg_color white
orient ligand
zoom ligand, 10
save /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/pose3_ifp.pse, format=pse
quit
