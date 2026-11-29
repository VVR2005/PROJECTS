# Graph Report - Project-Prometheus  (2026-10-25)

## Corpus Check
- cluster-only mode — file stats not available

## Summary
- 424 nodes · 768 edges · 45 communities (21 shown, 24 thin omitted)
- Extraction: 98% EXTRACTED · 2% INFERRED · 0% AMBIGUOUS · INFERRED: 18 edges (avg confidence: 0.85)
- Token cost: 0 input · 0 output

## Community Hubs (Navigation)
- os
- prometheus.sh
- indicator.py
- prometheus.py
- make_report.py
- main
- setup_and_run
- config.py
- mdcore.py
- snapgrid.py
- run_split_fix_merge
- prometheus_run.sh
- build_report
- trend_note
- ess_tau
- get_best_platform
- round_ylim
- solvate_system
- _values
- _pca_projection
- _style_legend_handle
- _BoxedSection
- seamless_preflight
- _wrap
- _isnum
- extreme_table
- check_input_roles
- prepare
- _lig_dist_index_sets
- do_contacts
- do_dccm
- do_hbonds
- do_ligand_rmsd
- do_pca
- do_rg
- do_rmsf
- do_salt_bridges
- do_water_bridges
- drop_first_frame
- drop_reference_frame
- fmt_value
- image_distance
- trend
- wilson_ci
- read_trace

## God Nodes (most connected - your core abstractions)
1. `setup_and_run()` - 22 edges
2. `build_report()` - 17 edges
3. `_axes()` - 13 edges
4. `band_colour()` - 13 edges
5. `main()` - 13 edges
6. `main()` - 13 edges
7. `_round()` - 12 edges
8. `run_split_fix_merge()` - 10 edges
9. `trend_note()` - 8 edges
10. `solvate_system()` - 8 edges

## Surprising Connections (you probably didn't know these)
- `draw_indicator()` --calls--> `draw()`  [EXTRACTED]
  analysis/make_report.py → analysis/indicator.py

## Import Cycles
- None detected.

## Communities (45 total, 24 thin omitted)

### Community 0 - "os"
Cohesion: 0.12
Nodes (13): main(), main(), main(), main(), main(), main(), main(), main() (+5 more)

### Community 1 - "prometheus.sh"
Cohesion: 0.12
Nodes (34): ask_path(), autodetect_from_dir(), box(), check_deps(), collect_inputs(), confirm(), detect_python(), die() (+26 more)

### Community 2 - "indicator.py"
Cohesion: 0.14
Nodes (25): _arcdot(), _axes(), band_colour(), band_word(), _blocks(), _capsule(), _chips(), _dot() (+17 more)

### Community 4 - "make_report.py"
Cohesion: 0.09
Nodes (3): svg_aspect(), svg_to_pdf_page(), _unit_suffix()

### Community 5 - "main"
Cohesion: 0.10
Nodes (10): _enable_line_buffering(), get_run_times(), interactive_mode(), main(), parse_batch_file(), preflight_checks(), print_intro_banner(), print_run_requirements() (+2 more)

### Community 6 - "setup_and_run"
Cohesion: 0.12
Nodes (15): adaptive_minimization(), apply_failsafe_hmr(), check_system_stability(), _file_digest(), get_best_reporter(), load_cached_system(), load_checkpoint(), run_benchmark() (+7 more)

### Community 7 - "config.py"
Cohesion: 0.15
Nodes (7): get(), ions(), load(), _merge(), structural_metals(), _toml_path(), water()

### Community 8 - "mdcore.py"
Cohesion: 0.13
Nodes (3): count_axis(), do_dssp(), find_ligand()

### Community 9 - "snapgrid.py"
Cohesion: 0.20
Nodes (7): average_snapshots(), check_uniform(), composite(), create_super_grid(), list_images(), load_font(), main()

### Community 10 - "run_split_fix_merge"
Cohesion: 0.16
Nodes (10): ambertools_available(), build_ligand_template_generator(), classify_residues(), extract_residue_as_rdkit_mol(), prepare_ligand_from_template(), resolve_ligand_ff(), run_split_fix_merge(), sanitize_pdb_atom_names() (+2 more)

### Community 11 - "prometheus_run.sh"
Cohesion: 0.23
Nodes (8): ask_text(), ask_yn(), die(), error(), ok(), select_one(), prometheus_run.sh script, usage()

### Community 12 - "build_report"
Cohesion: 0.18
Nodes (6): build_report(), draw_analysis_page_rl(), draw_contact_sheet(), find_dir(), main(), stat_line()

### Community 13 - "trend_note"
Cohesion: 0.20
Nodes (6): _fmt(), indicator_for(), overview_rows(), rmsf_note(), series_status(), trend_note()

### Community 14 - "ess_tau"
Cohesion: 0.22
Nodes (5): block_sem(), drift_test(), ess_tau(), print_stats(), summary()

### Community 15 - "get_best_platform"
Cohesion: 0.25
Nodes (4): detect_threads(), get_best_platform(), _gpu_tune(), supported_precisions()

### Community 16 - "round_ylim"
Cohesion: 0.29
Nodes (4): _is_mult(), _nice_step(), round_ylim(), save_svg()

### Community 17 - "solvate_system"
Cohesion: 0.29
Nodes (5): center_solute_complex(), center_solvated_system_in_box(), section(), solvate_system(), wrap_ligand_to_protein()

### Community 18 - "_values"
Cohesion: 0.33
Nodes (3): _first_frame_is_zero(), _series_rows(), _values()

### Community 19 - "_pca_projection"
Cohesion: 0.33
Nodes (3): pca_note(), _pca_projection(), read_csv()

### Community 20 - "_style_legend_handle"
Cohesion: 0.33
Nodes (3): style(), style_legend(), _style_legend_handle()

### Community 22 - "seamless_preflight"
Cohesion: 0.33
Nodes (4): count_good_dcd_frames(), patch_dcd_frame_count(), seamless_preflight(), truncate_dcd_to()

## Knowledge Gaps
- **1 isolated node(s):** `SELECTED`
  These have ≤1 connection - possible missing edges. (Counts symbols only; 183 node(s) total have ≤1 connection when file, concept and rationale nodes are included.)
- **24 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `interactive_mode()` connect `main` to `prometheus.py`?**
  _High betweenness centrality (0.021) - this node is a cross-community bridge._
- **What connects `SELECTED` to the rest of the system?**
  _1 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `os` be split into smaller, more focused modules?**
  _Cohesion score 0.11627906976744186 - nodes in this community are weakly interconnected._
- **Why does `_BoxedSection` connect `_BoxedSection` to `prometheus.py`?**
  _High betweenness centrality (0.021) - this node is a cross-community bridge._
- **Should `prometheus.sh` be split into smaller, more focused modules?**
  _Cohesion score 0.11740890688259109 - nodes in this community are weakly interconnected._
- **Why does `main()` connect `main` to `solvate_system`, `prometheus.py`?**
  _High betweenness centrality (0.013) - this node is a cross-community bridge._
- **Should `indicator.py` be split into smaller, more focused modules?**
  _Cohesion score 0.13968253968253969 - nodes in this community are weakly interconnected._