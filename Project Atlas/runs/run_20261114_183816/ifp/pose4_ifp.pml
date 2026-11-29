reinitialize
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/prepared/1HSG_clean.pdb, protein
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/ligand_pose4.sdf, ligand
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
distance hydrophobic_ASN88_1, ligand and index 28, protein and index 1383
color grey50, hydrophobic_ASN88_1
distance hydrophobic_ASN88_2, ligand and index 51, protein and index 1383
color grey50, hydrophobic_ASN88_2
distance hydrophobic_GLN7_3, ligand and index 37, protein and index 1683
color grey50, hydrophobic_GLN7_3
distance hydrophobic_GLN7_4, ligand and index 38, protein and index 1683
color grey50, hydrophobic_GLN7_4
distance hydrophobic_GLN7_5, ligand and index 39, protein and index 1683
color grey50, hydrophobic_GLN7_5
distance hydrophobic_GLN7_6, ligand and index 40, protein and index 1683
color grey50, hydrophobic_GLN7_6
distance hydrophobic_TRP6_7, ligand and index 46, protein and index 1666
color grey50, hydrophobic_TRP6_7
distance hydrophobic_TRP6_8, ligand and index 47, protein and index 1666
color grey50, hydrophobic_TRP6_8
distance hydrophobic_TRP6_9, ligand and index 47, protein and index 1670
color grey50, hydrophobic_TRP6_9
distance hydrophobic_TRP6_10, ligand and index 48, protein and index 1666
color grey50, hydrophobic_TRP6_10
distance hydrophobic_TRP6_11, ligand and index 48, protein and index 1670
color grey50, hydrophobic_TRP6_11
distance hydrophobic_TRP6_12, ligand and index 49, protein and index 1666
color grey50, hydrophobic_TRP6_12
distance hydrophobic_TRP6_13, ligand and index 49, protein and index 1670
color grey50, hydrophobic_TRP6_13
distance hydrophobic_TRP6_14, ligand and index 50, protein and index 1670
color grey50, hydrophobic_TRP6_14
pseudoatom lp_15, pos=[7.236,38.537,2.946]
pseudoatom pp_15, pos=[9.192,38.404,0.903]
distance hbond_TRP6_15, lp_15, pp_15
color blue, hbond_TRP6_15
pseudoatom lp_16, pos=[9.194,41.616,6.178]
pseudoatom pp_16, pos=[12.675,43.505,2.829]
distance pi_TRP6_16, lp_16, pp_16
color violet, pi_TRP6_16
pseudoatom lp_17, pos=[7.075,36.478,0.993]
pseudoatom pp_17, pos=[8.247,34.557,2.165]
distance hbond_ARG87_17, lp_17, pp_17
color blue, hbond_ARG87_17
group hydrophobic, hydrophobic_ASN88_1 hydrophobic_ASN88_2 hydrophobic_GLN7_3 hydrophobic_GLN7_4 hydrophobic_GLN7_5 hydrophobic_GLN7_6 hydrophobic_TRP6_7 hydrophobic_TRP6_8 hydrophobic_TRP6_9 hydrophobic_TRP6_10 hydrophobic_TRP6_11 hydrophobic_TRP6_12 hydrophobic_TRP6_13 hydrophobic_TRP6_14
group hbond, hbond_TRP6_15 hbond_ARG87_17
group pi, pi_TRP6_16
label (chain B and resi 6 and name CA), "TRP6 [hbond,hydrophobic,pi]"
set label_size, 16
set label_color, yellow
label (chain B and resi 7 and name CA), "GLN7 [hydrophobic]"
set label_size, 16
set label_color, yellow
label (chain A and resi 29 and name CA), "ASP29"
set label_size, 16
set label_color, yellow
label (chain A and resi 30 and name CA), "ASP30"
set label_size, 16
set label_color, yellow
label (chain A and resi 72 and name CA), "ILE72"
set label_size, 16
set label_color, yellow
label (chain A and resi 73 and name CA), "GLY73"
set label_size, 16
set label_color, yellow
label (chain A and resi 74 and name CA), "THR74"
set label_size, 16
set label_color, yellow
label (chain A and resi 87 and name CA), "ARG87 [hbond]"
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
save /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/pose4_ifp.pse, format=pse
quit
