reinitialize
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/prepared/1HSG_clean.pdb, protein
load /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/ligand_pose5.sdf, ligand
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
distance hydrophobic_ASN88_1, ligand and index 29, protein and index 1383
color grey50, hydrophobic_ASN88_1
distance hydrophobic_ASN88_2, ligand and index 50, protein and index 1383
color grey50, hydrophobic_ASN88_2
distance hydrophobic_ASN88_3, ligand and index 51, protein and index 1383
color grey50, hydrophobic_ASN88_3
pseudoatom lp_4, pos=[9.833,40.308,7.575]
pseudoatom pp_4, pos=[12.419,39.481,8.723]
distance hbond_ASN88_4, lp_4, pp_4
color blue, hbond_ASN88_4
distance hydrophobic_GLN92_5, ligand and index 28, protein and index 1452
color grey50, hydrophobic_GLN92_5
distance hydrophobic_TRP6_6, ligand and index 37, protein and index 1666
color grey50, hydrophobic_TRP6_6
distance hydrophobic_TRP6_7, ligand and index 37, protein and index 1670
color grey50, hydrophobic_TRP6_7
distance hydrophobic_TRP6_8, ligand and index 38, protein and index 1656
color grey50, hydrophobic_TRP6_8
distance hydrophobic_TRP6_9, ligand and index 38, protein and index 1662
color grey50, hydrophobic_TRP6_9
distance hydrophobic_TRP6_10, ligand and index 38, protein and index 1666
color grey50, hydrophobic_TRP6_10
distance hydrophobic_TRP6_11, ligand and index 38, protein and index 1670
color grey50, hydrophobic_TRP6_11
distance hydrophobic_TRP6_12, ligand and index 39, protein and index 1666
color grey50, hydrophobic_TRP6_12
distance hydrophobic_TRP6_13, ligand and index 39, protein and index 1670
color grey50, hydrophobic_TRP6_13
distance hydrophobic_TRP6_14, ligand and index 40, protein and index 1666
color grey50, hydrophobic_TRP6_14
distance hydrophobic_TRP6_15, ligand and index 40, protein and index 1670
color grey50, hydrophobic_TRP6_15
distance hydrophobic_TRP6_16, ligand and index 41, protein and index 1666
color grey50, hydrophobic_TRP6_16
distance hydrophobic_TRP6_17, ligand and index 41, protein and index 1670
color grey50, hydrophobic_TRP6_17
distance hydrophobic_TRP6_18, ligand and index 42, protein and index 1666
color grey50, hydrophobic_TRP6_18
distance hydrophobic_TRP6_19, ligand and index 42, protein and index 1670
color grey50, hydrophobic_TRP6_19
pseudoatom lp_20, pos=[8.242,41.960,4.110]
pseudoatom pp_20, pos=[12.675,43.505,2.829]
distance pi_TRP6_20, lp_20, pp_20
color violet, pi_TRP6_20
pseudoatom lp_21, pos=[8.242,41.960,4.110]
pseudoatom pp_21, pos=[12.969,42.747,0.819]
distance pi_TRP6_21, lp_21, pp_21
color violet, pi_TRP6_21
group hydrophobic, hydrophobic_ASN88_1 hydrophobic_ASN88_2 hydrophobic_ASN88_3 hydrophobic_GLN92_5 hydrophobic_TRP6_6 hydrophobic_TRP6_7 hydrophobic_TRP6_8 hydrophobic_TRP6_9 hydrophobic_TRP6_10 hydrophobic_TRP6_11 hydrophobic_TRP6_12 hydrophobic_TRP6_13 hydrophobic_TRP6_14 hydrophobic_TRP6_15 hydrophobic_TRP6_16 hydrophobic_TRP6_17 hydrophobic_TRP6_18 hydrophobic_TRP6_19
group hbond, hbond_ASN88_4
group pi, pi_TRP6_20 pi_TRP6_21
label (chain B and resi 6 and name CA), "TRP6 [hydrophobic,pi]"
set label_size, 16
set label_color, yellow
label (chain A and resi 60 and name CA), "ASP60"
set label_size, 16
set label_color, yellow
label (chain A and resi 72 and name CA), "ILE72"
set label_size, 16
set label_color, yellow
label (chain A and resi 74 and name CA), "THR74"
set label_size, 16
set label_color, yellow
label (chain A and resi 88 and name CA), "ASN88 [hbond,hydrophobic]"
set label_size, 16
set label_color, yellow
label (chain A and resi 91 and name CA), "THR91"
set label_size, 16
set label_color, yellow
label (chain A and resi 92 and name CA), "GLN92 [hydrophobic]"
set label_size, 16
set label_color, yellow
show spheres, lp_* or pp_*
set sphere_scale, 0.15
show dashes
enable *
bg_color white
orient ligand
zoom ligand, 10
save /home/vr/Desktop/Project Atlas/runs/run_20261114_183816/ifp/pose5_ifp.pse, format=pse
quit
