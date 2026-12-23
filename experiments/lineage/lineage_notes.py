"""Hand-written part of the manuscript lineage map, read by build_lineage.py.

build_lineage.py scans the code for file reads, writes and imports and checks them against what is written here.
Edit this file when the manuscript changes (new figure or table, a table pasted by hand, a hard-coded number).

NODES: one dict per box.
  id     short token, letters/digits/underscore (used in the page URL, e.g. lineage.html#fig3)
  t      item | out | script | nb | data | mem | const | lib | raw | param
  label  box title; k: short key for manuscript items ("Fig. 3"); grp: sidebar group for manuscript items
  src    source file (repo-relative) for code nodes; fn: function name(s) and/or anchor: regex of the line where the
         node's code starts (it runs to the next anchor in the same file). Line numbers are looked up at build time.
  match  regex searched in the file names the code mentions ({var} parts become *) to tie them to this file node
  path   shown path for file nodes; desc, run, tex: text for the detail panel
  flags  [(kind, text)], kind in hand | inferred | nowriter | hardcoded | unused | side
  legacy 1 = not used by the current manuscript
EDGES: "a b" means a is read by b, or a produces b. Separate with ';' or new lines.
INDIRECT: edges the scan cannot see (imports, helper calls, in-memory tables); they are not reported as missing.
"""

E = 'experiments/'
EXP = r'(^|/)'

NODES = [
    # ---------------------------------------------------------------- manuscript items
    dict(id='fig1', t='item', k='Fig. 1', label='Distributed QCSC overview (hand-drawn)', grp='Main text', tex='fig:overview2, fig:overview_SQD · MANUSCRIPT.tex',
         path='images/diagrams/overview2.png, images/diagrams/overview_SQD.png',
         desc='Two schematics drawn by hand (SVG exported to PNG; copies in experiments/GMJ_Figures/overview2.png and overview_SQD.png). No script or data.',
         flags=[('hand', 'Drawn by hand; nothing in the repo generates it. manuscript_figures.py fig1() makes an older, unused fig1_overview.pdf.')]),
    dict(id='fig2', t='item', k='Fig. 2', label='Diatomic comparison with classical references', grp='Main text', tex='fig:diatomics_parity · MANUSCRIPT.tex',
         path='images/gmj/dlucjlucjVSclassical_diatomics.png',
         desc='Box plots of LUCJ/dLUCJ (L=1,3) deviation from HF, CASCI, HCI and DMRG (rows 1-4) and dLUCJ - LUCJ at equal L (row 5), by multiplicity and basis.',
         flags=[('hand', 'Uploaded to Overleaf images/gmj/ by hand after rerunning PlotsDiatomics.ipynb.')]),
    dict(id='fig3', t='item', k='Fig. 3', label='Hydrogen chains vs classical references', grp='Main text', tex='fig:chains_parity · MANUSCRIPT.tex',
         path='images/gmj/dlucjlucjVSclassical_Hchains.png',
         desc='Bars: LUCJ and dLUCJ (L=1, 8×10⁴) deviation from HF, the best classical energy, HCI (lowest over thresholds) and DMRG per chain and basis (classical_refs.csv, since 2026-11-19); bottom row dLUCJ − LUCJ.',
         flags=[('hand', 'Uploaded to Overleaf images/gmj/ by hand after rerunning PlotsHchains.ipynb.')]),
    dict(id='fig4', t='item', k='Fig. 4 (dropped)', label='What the raw samples contain', grp='Main text', tex='fig:counts · MANUSCRIPT.tex', path='images/final/fig4_counts.pdf',
         desc='STO-3G chains H₂₆–H₅₀. a: single excitations of the HF determinant found. b: mean excitation level relative to random. '
              'c: excitation-level histogram of dLUCJ strings for H₂₆ and H₄₂ against the uniform-random distribution.',
         flags=[('unused', 'Commented out in MANUSCRIPT.tex (checked 2026-11-05); not in the current manuscript.')]),
    dict(id='tab1', t='item', k='Table 1', label='Scaling of quantum resources', grp='Main text', tex='tab:scaling · MANUSCRIPT.tex', path='MANUSCRIPT.tex (hand-written table)',
         desc=r'Written by hand. Its data entries are the \num… macros from macros.tex (g_α coefficient, qUCCSD/UpCCGSD/UpCCD gate counts, g_α and κ² for H₅₀, '
              'H₃₄ QPU time), plus one value typed in directly. The literature rows (phase estimation, VQE) cite references.',
         flags=[('hand', '"g = 9,548" (LUCJ row) is typed in. It equals two_qubit_count in 80000_H50_STO-3G_L1_real_ibm_quebec_LUCJ_meta.json (checked 25 Sep 2026).')]),
    dict(id='text', t='item', k='In-text numbers', label='Macros quoted in the text', grp='Main text', tex='MANUSCRIPT.tex preamble', path='MANUSCRIPT.tex (preamble)',
         desc=r'numbers.tex (\ndia…, \Hzsix…, \Hthreefour…, \nsing…, \nvalid…, \etwoq…, \ncz…, \dcz…) and macros.tex (\numgcoef, \numqpurate, …) are pasted into '
              'the preamble and used throughout Results and Discussion.',
         flags=[('hand', 'Pasted into the preamble by hand. Re-paste after rerunning manuscript_numbers.py or resource_scaling_tables.py.')]),
    dict(id='ed2', t='item', k='ED Fig. 2 (dropped)', label='Solver ceiling vs exact FCI', grp='Extended Data', tex='ed:ceiling · MANUSCRIPT.tex', path='images/final/ed2_solver_ceiling.pdf',
         desc='Gap between the full-space PySCF SQD solver and the exact spin-adapted FCI energy, by multiplicity (a) and against FCI dimension (b).',
         flags=[('unused', 'Commented out in MANUSCRIPT.tex (checked 2026-11-05); not in the current manuscript.')]),
    dict(id='ts1', t='item', k='Table S1', label='Diatomic electronic-structure data', grp='Supplementary', tex='tab:diatomicdata · SI.tex', path='SI.tex',
         desc='Symmetry, 2S, charge, frozen/active orbitals and electrons for the 35 diatomics.',
         flags=[('hand', 'LaTexTables.ipynb prints the LaTeX with DataFrame.to_latex(); the SI version was edited by hand.')]),
    dict(id='ts2', t='item', k='Table S2', label='Hydrogen-chain electronic-structure data', grp='Supplementary', tex='tab:h2ndata · SI.tex', path='SI.tex',
         desc='Active spaces of H₂–H₅₀.', flags=[('hand', 'Printed by LaTexTables.ipynb and pasted by hand.')]),
    dict(id='ts3', t='item', k='Table S3', label='Polyacene electronic-structure data', grp='Supplementary', tex='tab:nacenedata · SI.tex', path='SI.tex',
         desc='Active spaces of undecacene, dodecacene, icosacene and henicosacene.', flags=[('hand', 'Printed by LaTexTables.ipynb and pasted by hand.')]),
    dict(id='ts4', t='item', k='Table S4', label='Circuit metadata, diatomics', grp='Supplementary', tex='tab:diatomic_circuits · SI.tex', path='SI.tex',
         desc='LUCJ (ibm_quebec) qubits, depth, 2Q depth and gates; dLUCJ (ibm_aachen) g_α/g_β and 2Q depth (maxima over the QPD subexperiments, read from the saved *_alpha/beta.qpy), κ², QPD subexperiments and shots per subexperiment.'),
    dict(id='ts5', t='item', k='Table S5', label='Circuit metadata, chains and polyacenes', grp='Supplementary', tex='tab:chain_circuits · SI.tex', path='SI.tex',
         desc='LUCJ (8×10⁴ ibm_quebec run, else 8×10⁴ ibm_pittsburgh run) and dLUCJ (ibm_pittsburgh, 8×10⁴) circuit statistics.'),
    dict(id='ts_rc', t='item', k='SI table', label='Hardware vs random bitstrings, chains and polyacenes', grp='Supplementary', tex='tab:random_chains · SI.tex', path='SI.tex',
         desc='Recovered correlation-energy fraction from hardware and from paired uniformly random bitstrings (same n_b).',
         flags=[('hand', 'Body pasted from tab_random_chains.tex into SI.tex.')]),
    dict(id='ts_sd', t='item', k='SI table', label='Raw-count diagnostics by spin sector', grp='Supplementary', tex='tab:sector_diag · SI.tex', path='SI.tex',
         desc='Valid fraction and mean excitation level of the alpha and beta strings, LUCJ and dLUCJ on ibm_pittsburgh with 8x10^4 evaluations.',
         flags=[('hand', 'Body pasted from tab_sector_diag.tex into SI.tex; the caption was split into one sentence per line.')]),
    dict(id='ts_qc', t='item', k='SI table', label='Circuit size and device calibration of every hardware run', grp='Supplementary', tex='tab:qpu_calibration · SI.tex', path='SI.tex',
         desc='CZ count/depth per executed circuit next to the median CZ, sqrt(X) and readout error and T1/T2 over the qubits and couplers used, at execution time.',
         flags=[('hand', 'Body pasted from tab_qpu_calibration.tex into SI.tex. ibm_quebec jobs (8x10^4 LUCJ, H26 on) are not visible from the current IBM Quantum instances; their calibration is listed as --.')]),
    dict(id='ts6', t='item', k='Table S6', label='Diatomic benchmark by spin multiplicity', grp='Supplementary', tex='tab:diatomic_control · SI.tex', path='SI.tex',
         desc='Cases, ceiling = FCI, and within 1.6 mEh / within 1 µEh / full subspace for LUCJ, dLUCJ and random strings, by singlet/doublet/triplet.',
         flags=[('hand', 'circuit_tables.py writes only the table rows (tab_diatomic_control_rows.tex); the caption and header in SI.tex are '
                         'hand-written. The exact-FCI fix of 25 Sep 2026 (commit 8248e4c) changed the Ceiling column (all: 96 → 85), so re-paste the rows.')]),
    dict(id='ts_nw', t='item', k='SI table', label='Weighting of the signed dLUCJ quasi-probabilities', grp='Supplementary', tex='tab:negative_weight_modes · SI.tex', path='SI.tex',
         desc='Median E - E_FCI and paired E - E_clip for uniform/clip/nearest/abs weights; 9 diatomics (3 per spin), 4 bases, L1/L3, spb 10/20/50, 3 seeds.',
         flags=[('hand', 'Body pasted from tab_negative_weight_modes.tex into SI.tex; the section text quotes kept-string shares and median subspace sizes from negative_weight_modes.csv.')]),
    dict(id='ts7', t='item', k='Table S7', label='Energies of the chains and polyacenes', grp='Supplementary', tex='tab:chain_energies · SI.tex', path='SI.tex',
         desc='E_HF, E_CASCI, E_HCI (lowest over the 5e-4/1e-5/1e-6 scan, threshold marked), E_DMRG (M=1000, M=4000 for undecacene/dodecacene) and E - E_ref (best classical) for LUCJ and dLUCJ, both shot budgets.'),
    dict(id='ts7b', t='item', k='Table S7b', label='Chains and polyacenes against each classical reference', grp='Supplementary', tex='tab:chain_refgaps · SI.tex', path='SI.tex',
         desc='E - E_best, E - E_HCI and E - E_DMRG (mEh) for the run sets of tab:chain_energies (added 2026-11-19).'),
    dict(id='ts8', t='item', k='Table S8', label='Diagnostics of the raw counts', grp='Supplementary', tex='tab:diag · SI.tex', path='SI.tex',
         desc='Valid-shot fraction, random baseline, mean excitation level, closest valid string to HF (ℓ_min) and single and same-spin double excitations of the HF determinant found, '
              'H₂₆ and larger, 8×10⁴ and 10⁶ shots. dLUCJ rows from the signed counts. ℓ_min = closest valid determinant with nonzero weight (min_excitation_nz), since abs weighting lets negative-weight strings enter configuration recovery (2026-12-22).'),
    dict(id='ts10', t='item', k='Table S9', label='Gate counts of alternative ansätze', grp='Supplementary', tex='tab:ansatz · SI.tex', path='SI.tex',
         desc='qUCCSD, UpCCGSD, UpCCD (JW, one Trotter step) at N = 10, 26, 50 against measured dLUCJ half circuits.'),
    dict(id='sfig', t='item', k='SI figure', label='Diatomic energies by SQD solver', grp='Supplementary', tex='fig:diatomic_solvers · SI.tex', path='images/gmj/si_diatomic_solvers.png',
         desc='E_SQD - E_FCI for PySCF, Dice and Fulqrum on identical counts, singlet/doublet/triplet (a-c); LUCJ blue, dLUCJ orange.',
         flags=[('hand', 'Uploaded to Overleaf images/gmj/ by hand after rerunning PlotsDiatomics.ipynb (last cell; moved there from manuscript_figures.py si_solvers()).')]),
    dict(id='sfig_par', t='item', k='SI figure', label='dLUCJ vs LUCJ, diatomics', grp='Supplementary', tex='fig:diatomics_parity_si · SI.tex', path='images/gmj/dLUCJ_vs_LUCJ_diatomics.png',
         desc='dLUCJ vs LUCJ energies for the diatomics.', flags=[('hand', 'Uploaded to Overleaf images/gmj/ by hand after rerunning PlotsDiatomics.ipynb.')]),
    dict(id='sfig_chpar', t='item', k='SI figure', label='dLUCJ vs LUCJ, hydrogen chains', grp='Supplementary', tex='fig:chains_parity_si · SI.tex', path='images/gmj/dLUCJ_vs_LUCJ_H2n.png',
         desc='dLUCJ vs LUCJ energies for the hydrogen chains (was Fig. 3a).', flags=[('hand', 'Uploaded to Overleaf images/gmj/ by hand after rerunning PlotsHchains.ipynb.')]),
    dict(id='sfig_ohd', t='item', k='SI figure', label='Sampling overhead by basis and depth', grp='Supplementary', tex='fig:overhead_dist (a, b) · SI.tex',
         path='images/gmj/SamplingOverhead_by_basis_per_dataset.png, images/gmj/SamplingOverhead_by_depth_per_dataset.png',
         desc='QPD sampling overhead per dataset, by basis (a) and by circuit depth (b).', flags=[('hand', 'Uploaded to Overleaf images/gmj/ by hand after rerunning PlotsSamplingOverhead.ipynb. The strip-plot jitter is random, so reruns move the dots slightly.')]),
    dict(id='sfig_ohs', t='item', k='SI figure', label='Sampling overhead vs system and circuit size', grp='Supplementary', tex='fig:overhead_size (a, b) · SI.tex',
         path='images/gmj/SamplingOverhead_Hchains_Polyacenes.png, images/gmj/SamplingOverhead_vs_circuit_size.png',
         desc='Sampling overhead for the H chains and polyacenes (a) and against circuit size (b).', flags=[('hand', 'Uploaded to Overleaf images/gmj/ by hand after rerunning PlotsSamplingOverhead.ipynb.')]),
    dict(id='o_fig1', t='out', label='fig1_overview.pdf', path=E + 'manuscript_figures/fig1_overview.pdf', match=r'fig1_overview\.(pdf|png)$', flags=[('unused', 'Older version of this figure; the manuscript now uses the GMJ_Figures PNG (or, for Fig. 1, a hand drawing).')]),
    dict(id='d_bestH2', t='data', label='best_Hchains_v2_<SHOTS>.xlsx', path=E + 'best_Hchains_v2_{80000,1000000}.xlsx', match=r'best_Hchains_v2_[^/]*\.xlsx$',
         desc='Best v2 (batch-fixed) SQD energy per chain, basis and method; written by compile_energies.py, read by PlotsHchains.ipynb.'),
    dict(id='d_bestA2', t='data', label='best_nacenes_v2_<SHOTS>.xlsx', path=E + 'best_nacenes_v2_{80000,1000000}.xlsx', match=r'best_nacenes_v2_[^/]*\.xlsx$',
         desc='Best v2 SQD energy per polyacene; written by compile_energies.py.'),
    dict(id='d_updia2', t='data', label='updated_postprocessed_diatomics_v2.xlsx', path=E + 'updated_postprocessed_diatomics_v2.xlsx', match=r'updated_postprocessed_diatomics_v2\.xlsx$',
         desc='v2 diatomic SQD energies; written by compile_energies.py.', flags=[('unused', 'Not read by the Fig. 2 notebook, which reads the PySCF sheet.')]),
    dict(id='d_bestH3', t='data', label='best_Hchains_v3_<SHOTS>.xlsx', path=E + 'best_Hchains_v3_{80000,1000000}.xlsx', match=r'best_Hchains_v3_[^/]*\.xlsx$',
         desc='compile_energies.py --v3 <mode>: dLUCJ from the 2026-12-01 signed-counts reruns (*_dLUCJ_v3_<mode>_energy_*.json), LUCJ from v2.'),
    dict(id='d_bestA3', t='data', label='best_nacenes_v3_<SHOTS>.xlsx', path=E + 'best_nacenes_v3_{80000,1000000}.xlsx', match=r'best_nacenes_v3_[^/]*\.xlsx$',
         desc='As best_Hchains_v3 for the polyacenes.'),
    dict(id='d_updia3', t='data', label='updated_*postprocessed_diatomics_v3.xlsx', match=r'updated_(pyscf_|combined_)?postprocessed_diatomics_v3\.xlsx$',
         path=E + 'updated_postprocessed_diatomics_v3.xlsx, updated_pyscf_postprocessed_diatomics_v3.xlsx, updated_combined_postprocessed_diatomics_v3.xlsx',
         desc='Diatomic sheets with the dLUCJ rows from the signed-counts reruns (diatomic_solvers_rerun.py / repostprocess_v2.py).'),
    dict(id='d_rc3', t='data', label='random_control_v3.xlsx', path=E + 'random_control_v3.xlsx', match=r'random_control_v3\.xlsx$',
         desc='RANDOM controls (unchanged, v2) paired with the v3 hardware results.'),
    dict(id='d_qinv', t='data', label='qpu_job_inventory.json', path=E + 'manuscript_data/qpu_job_inventory.json', match=r'qpu_job_inventory\.json$',
         desc='Every chain/acene jobid file resolved on the IBM Quantum platform: account, backend, creation time (None if not retrievable).'),
    dict(id='d_qcal', t='data', label='qpu_calibration.csv', path=E + 'manuscript_data/qpu_calibration.csv', match=r'qpu_calibration\.csv$',
         desc='Per run: backend calibration at execution time, medians over the physical qubits and CZ couplers of the local ISA .qpy circuits.'),
    dict(id='d_rc2', t='data', label='random_control_v2.xlsx', path=E + 'random_control_v2.xlsx', match=r'random_control_v2\.xlsx$',
         desc='Each RANDOM-bitstring run paired with its hardware run; written by compile_energies.py, read by PlotsHchains.ipynb.'),
    dict(id='d_helpers', t='data', label='plot-notebook helper tables', match=r'(^|/)(qubitcount\.csv|done\.csv|diatomic_scf_guess\.xlsx|diatomic_FCI_STO-3G_Energies\.xlsx)$',
         path=E + 'qubitcount.csv, done.csv, molecules/diatomics/diatomic_scf_guess.xlsx, classical_data/diatomic_FCI_STO-3G_Energies.xlsx',
         desc='Small tables the plot notebooks read (qubit counts, finished-run list, multiplicities, STO-3G FCI). diatomic_scf_guess.xlsx sets the multiplicity columns of Fig. 2.',
         flags=[('hand', 'Which of these reach the Fig. 2/3 panels (beyond diatomic_scf_guess.xlsx) has not been checked cell by cell.')]),
    dict(id='g_rcost', t='script', label='v2_run_cost.py', src=E + 'v2_run_cost.py', run='python v2_run_cost.py'),
    dict(id='r_sacct', t='raw', label='Slurm accounting + v2 job logs', path=E + 'v2_jobs/sacct_<cluster>.txt, v2_jobs/logs/<cluster>/v2_*, v2_jobs/logs/trillium/packs/*.sh',
         match=r'v2_jobs/(sacct_\w+\.txt|logs/trillium/packs)', desc='sacct dumps and job logs fetched from Nibi, Fir and Trillium on 2026-11-05.'),
    dict(id='d_rcost', t='data', label='v2_run_cost.csv', path=E + 'manuscript_data/v2_run_cost.csv', match=r'v2_run_cost\.csv$',
         desc='Core-hours, wall time and peak memory of each v2 SQD run.', flags=[('hand', 'Core counts differ between runs (4-96); H50 cc-pVTZ ran on 4 cores, so its core-hours are not comparable with the 48-96-core runs.')]),
    dict(id='o_gmj_ecd', t='out', label='Ecorr_vs_depth_Hchains.png', path=E + 'GMJ_Figures/Ecorr_vs_depth_Hchains.png', match=r'Ecorr_vs_depth_Hchains\.png$',
         flags=[('unused', 'Not in the manuscript yet.')]),
    dict(id='o_gmj_sfig', t='out', label='si_diatomic_solvers.png', path=E + 'GMJ_Figures/si_diatomic_solvers.png', match=r'GMJ_Figures/si_diatomic_solvers\.png$'),
    dict(id='o_gmj_dpar', t='out', label='dLUCJ_vs_LUCJ_diatomics.png', path=E + 'GMJ_Figures/dLUCJ_vs_LUCJ_diatomics.png', match=r'dLUCJ_vs_LUCJ_diatomics\.png$'),
    dict(id='o_gmj_ohd', t='out', label='SamplingOverhead_by_{basis,depth}_per_dataset.png', path=E + 'GMJ_Figures/SamplingOverhead_by_{basis,depth}_per_dataset.png', match=r'SamplingOverhead_by_(basis|depth)_per_dataset\.png$'),
    dict(id='o_gmj_ohs', t='out', label='SamplingOverhead_{Hchains_Polyacenes,vs_circuit_size}.png', path=E + 'GMJ_Figures/SamplingOverhead_{Hchains_Polyacenes,vs_circuit_size}.png', match=r'SamplingOverhead_(Hchains_Polyacenes|vs_circuit_size)\.png$'),
    dict(id='o_gmj_dia', t='out', label='dlucjlucjVSclassical_diatomics.png', path=E + 'GMJ_Figures/dlucjlucjVSclassical_diatomics.png', match=r'dlucjlucjVSclassical_diatomics\.png$'),
    dict(id='o_gmj_h2n', t='out', label='dLUCJ_vs_LUCJ_H2n.png', path=E + 'GMJ_Figures/dLUCJ_vs_LUCJ_H2n.png', match=r'dLUCJ_vs_LUCJ_H2n\.png$'),
    dict(id='o_gmj_hsh', t='out', label='shotScaledLogDevHChains.png', path=E + 'GMJ_Figures/shotScaledLogDevHChains.png', match=r'shotScaledLogDevHChains\.png$', flags=[('unused', 'Was Fig. 3b; replaced by dlucjlucjVSclassical_Hchains.png on 2026-11-05.')]),
    dict(id='o_gmj_hvr', t='out', label='dlucjlucjVSclassical_Hchains.png', path=E + 'GMJ_Figures/dlucjlucjVSclassical_Hchains.png', match=r'dlucjlucjVSclassical_Hchains\.png$'),
    dict(id='d_hvr', t='data', label='hchains_vs_references.csv', path=E + 'manuscript_data/hchains_vs_references.csv', match=r'hchains_vs_references\.csv$',
         desc='Signed deviations (mEh) plotted in Fig. 3, written by the same PlotsHchains.ipynb cell.'),
    dict(id='o_fig2', t='out', label='fig2_diatomics.pdf', path=E + 'manuscript_figures/fig2_diatomics.pdf', match=r'fig2_diatomics\.(pdf|png)$', flags=[('unused', 'Older version of this figure; the manuscript now uses the GMJ_Figures PNG (or, for Fig. 1, a hand drawing).')]),
    dict(id='o_fig3', t='out', label='fig3_chains.pdf', path=E + 'manuscript_figures/fig3_chains.pdf', match=r'fig3_chains\.(pdf|png)$', flags=[('unused', 'Older version of this figure; the manuscript now uses the GMJ_Figures PNG (or, for Fig. 1, a hand drawing).')]),
    dict(id='o_fig4', t='out', label='fig4_counts.pdf', path=E + 'manuscript_figures/fig4_counts.pdf', match=r'fig4_counts\.(pdf|png)$'),
    dict(id='o_ed2', t='out', label='ed2_solver_ceiling.pdf', path=E + 'manuscript_figures/ed2_solver_ceiling.pdf', match=r'ed2_solver_ceiling\.(pdf|png)$'),
    dict(id='o_sfig', t='out', label='si_diatomic_solvers.pdf', path=E + 'manuscript_figures/si_diatomic_solvers.pdf', match=r'si_diatomic_solvers\.pdf$', flags=[('unused', 'Replaced by the PlotsDiatomics.ipynb PNG.')]),
    dict(id='o_numbers', t='out', label='numbers.tex', path=E + 'manuscript_tables/numbers.tex', match=EXP + r'numbers\.tex$',
         desc=r'\newcommand macros for numbers quoted in the text.'),
    dict(id='o_macros', t='out', label='macros.tex', path=E + 'manuscript_tables/macros.tex', match=EXP + r'macros\.tex$',
         desc=r'\num… macros: g_α fit coefficient and residual, QPU rate, H₃₄ QPU time, g_α for H₃₄/H₄₂/H₅₀, κ² for H₅₀, ansatz gate counts.'),
    dict(id='o_tdc', t='out', label='tab_diatomic_circuits.tex', path=E + 'manuscript_tables/tab_diatomic_circuits.tex', match=r'tab_diatomic_circuits\.tex$'),
    dict(id='o_tcc', t='out', label='tab_chain_circuits.tex', path=E + 'manuscript_tables/tab_chain_circuits.tex', match=r'tab_chain_circuits\.tex$'),
    dict(id='o_tce', t='out', label='tab_chain_energies.tex', path=E + 'manuscript_tables/tab_chain_energies.tex', match=r'tab_chain_energies\.tex$'),
    dict(id='o_trg', t='out', label='tab_chain_refgaps.tex', path=E + 'manuscript_tables/tab_chain_refgaps.tex', match=r'tab_chain_refgaps\.tex$'),
    dict(id='d_crefs', t='data', label='classical_refs.csv', path=E + 'manuscript_data/classical_refs.csv', match=r'classical_refs\.csv$',
         desc='Per system: E_HF, E_CASCI, E_HCI (lowest over the threshold scan, hci_thr), E_HCI_default, E_DMRG (largest M, dmrg_M), E_DMRG_M1000, the extrapolated DMRG estimate, and E_best (lowest of CASCI/HCI/DMRG) with its source. Written by manuscript_data.py.'),
    dict(id='o_tce20', t='out', label='tab_chain_energies_20iter.tex', path=E + 'manuscript_tables/tab_chain_energies_20iter.tex', match=r'tab_chain_energies_20iter\.tex$'),
    dict(id='o_trc', t='out', label='tab_random_chains.tex', path=E + 'manuscript_tables/tab_random_chains.tex', match=r'tab_random_chains\.tex$'),
    dict(id='o_tctl', t='out', label='tab_diatomic_control_rows.tex', path=E + 'manuscript_tables/tab_diatomic_control_rows.tex', match=r'tab_diatomic_control_rows\.tex$',
         desc='Body rows of the diatomic-control table (singlet, doublet, triplet, all).'),
    dict(id='o_tdiag', t='out', label='tab_diag.tex', path=E + 'manuscript_tables/tab_diag.tex', match=r'tab_diag\.tex$'),
    dict(id='o_tans', t='out', label='tab_ansatz.tex', path=E + 'manuscript_tables/tab_ansatz.tex', match=r'tab_ansatz\.tex$'),

    # ---------------------------------------------------------------- code that makes the manuscript files
    dict(id='g_fig1', t='script', label='manuscript_figures.py · fig1()', src=E + 'manuscript_figures.py', fn=['fig1', '_box', '_arrow'], run='python manuscript_figures.py fig1',
         flags=[('side', 'Imports resource_scaling_tables, which runs that whole module and rewrites tab_diag, tab_ansatz '
                         'and macros.tex as a side effect.')]),
    dict(id='g_fig2', t='script', label='manuscript_figures.py · fig2()', src=E + 'manuscript_figures.py', fn='fig2', run='python manuscript_figures.py fig2'),
    dict(id='g_fig3', t='script', label='manuscript_figures.py · fig3()', src=E + 'manuscript_figures.py', fn='fig3', run='python manuscript_figures.py fig3'),
    dict(id='g_fig4', t='script', label='manuscript_figures.py · fig4()', src=E + 'manuscript_figures.py', fn=['fig4', 'hf_signal'], run='python manuscript_figures.py fig4',
         desc='Reads counts_diagnostics.csv for the 8×10⁴ LUCJ and dLUCJ series (a, b) and builds panel c from the H₂₆ and H₄₂ pittsburgh dLUCJ '
              'counts (hf_signal()).'),
    dict(id='g_ed2', t='script', label='manuscript_figures.py · ed2()', src=E + 'manuscript_figures.py', fn='ed2', run='python manuscript_figures.py ed2'),
    dict(id='g_sfig', t='script', label='manuscript_figures.py · si_solvers()', src=E + 'manuscript_figures.py', fn='si_solvers', run='python manuscript_figures.py si_solvers'),
    dict(id='g_ct_dia', t='script', label='circuit_tables.py · write_diatomics()', src=E + 'circuit_tables.py', fn=['write_diatomics', 'diatomic_rows'], run='python circuit_tables.py'),
    dict(id='g_ct_ch', t='script', label='circuit_tables.py · write_chains()', src=E + 'circuit_tables.py', fn=['write_chains', 'chain_rows'], run='python circuit_tables.py'),
    dict(id='g_qinv', t='script', label='qpu_job_inventory.py', src=E + 'qpu_job_inventory.py', run='python qpu_job_inventory.py (needs IBM_QUANTUM_TOKEN[_NA,_EU])'),
    dict(id='g_qcal', t='script', label='qpu_calibration.py', src=E + 'qpu_calibration.py', run='python qpu_calibration.py (~25 min, reads .qpy)'),
    dict(id='g_ct_qc', t='script', label='circuit_tables.py · write_qpu_calibration()', src=E + 'circuit_tables.py', fn=['write_qpu_calibration', 'esp_sector'], run='python circuit_tables.py'),
    dict(id='o_tqc', t='out', label='tab_qpu_calibration.tex', path=E + 'manuscript_tables/tab_qpu_calibration.tex', match=r'tab_qpu_calibration\.tex$'),
    dict(id='g_lse', t='script', label='lucj_sector_esp.py', src=E + 'lucj_sector_esp.py', run='DATA=<checkout with the .qpy files> python lucj_sector_esp.py',
         desc='Per-spin-sector ESP of the monolithic LUCJ circuits: gates in the backward light cone of the alpha (beta) measurements of the ISA circuit, '
              'with the median error rates of qpu_calibration.csv (Arno 11-27, point 1b).'),
    dict(id='d_lse', t='data', label='lucj_sector_esp.csv', path=E + 'manuscript_data/lucj_sector_esp.csv', match=EXP + r'lucj_sector_esp\.csv$',
         desc='Per LUCJ run: CZ count, CZ in the alpha and beta light cones, whole-circuit and per-sector ESP. Read by write_qpu_calibration().'),
    dict(id='g_sd', t='script', label='sector_diagnostics.py', src=E + 'sector_diagnostics.py', run='DATA=<checkout with the counts> python sector_diagnostics.py',
         desc='Valid fraction and mean excitation level of the alpha and beta strings separately, per measured shot and unweighted, LUCJ from counts.npz '
              'and dLUCJ from the raw registers in ~/dLUCJ_qpd_raw (Arno 11-27, point 1c).'),
    dict(id='d_sd', t='data', label='sector_diagnostics.csv', path=E + 'manuscript_data/sector_diagnostics.csv', match=EXP + r'sector_diagnostics\.csv$'),
    dict(id='o_tsd', t='out', label='tab_sector_diag.tex', path=E + 'manuscript_tables/tab_sector_diag.tex', match=r'tab_sector_diag\.tex$'),
    dict(id='d_ucd', t='data', label='uniform_control_dims.csv', path=E + 'manuscript_data/uniform_control_dims.csv', match=EXP + r'uniform_control_dims\.csv$',
         desc='RAMPS-selected dimension of the lowest-energy batch for the H34/H42 uniform controls and their hardware runs, parsed by hand from the '
              'Nibi/Fir job logs named in the file. Typed into tab:uniform_chains.',
         flags=[('hand', 'Values typed into tab:uniform_chains in SI.tex.')]),
    dict(id='g_ct_rc', t='script', label='circuit_tables.py · write_random_chains()', src=E + 'circuit_tables.py', fn='write_random_chains', run='python circuit_tables.py'),
    dict(id='g_ct_ctl', t='script', label='circuit_tables.py · write_diatomic_control()', src=E + 'circuit_tables.py', fn='write_diatomic_control',
         run='python circuit_tables.py'),
    dict(id='g_ct_en', t='script', label='circuit_tables.py · write_energies()', src=E + 'circuit_tables.py', fn='write_energies', run='python circuit_tables.py'),
    dict(id='g_ct_rg', t='script', label='circuit_tables.py · write_refgaps()', src=E + 'circuit_tables.py', fn='write_refgaps', run='python circuit_tables.py'),
    dict(id='g_ct_en20', t='script', label='circuit_tables.py · write_energies_20iter()', src=E + 'circuit_tables.py', fn='write_energies_20iter', run='python circuit_tables.py',
         desc='Runs repeated with 20 SQD iterations next to their 10-iteration value (tab:chain_energies_20iter, SI only).'),
    dict(id='m_circ', t='mem', label='circ (circuit statistics)', src=E + 'resource_scaling_tables.py', fn='meta', anchor=r'^# -+ circuits',
         desc='DataFrame built at import time: N, g_half (two_qubit_count_alpha), κ², cuts, QPD subexperiments, 2Q depth and g_lucj for H₂₆–H₅₀ and the '
              'acenes (STO-3G, L1). Also the fit g_α = a·N² over H₂₆–H₅₀.'),
    dict(id='g_rst_diag', t='script', label='resource_scaling_tables.py · diagnostics table', src=E + 'resource_scaling_tables.py', anchor=r'^# -+ diagnostics', run='python resource_scaling_tables.py'),
    dict(id='g_rst_of', t='script', label='resource_scaling_tables.py · ansatz counts and table', src=E + 'resource_scaling_tables.py', anchor=r'^# -+ ansatz gate counts',
         run='python resource_scaling_tables.py',
         desc='Reads the Tequila ansatz counts, extrapolates UCCSD beyond N = 18 and writes the ansatz table (tab_ansatz.tex).'),
    dict(id='g_rst_mac', t='script', label='resource_scaling_tables.py · macros', src=E + 'resource_scaling_tables.py', anchor=r'^# -+ macros', run='python resource_scaling_tables.py'),
    dict(id='g_mn', t='script', label='manuscript_numbers.py', src=E + 'manuscript_numbers.py', run='python manuscript_numbers.py'),
    dict(id='g_omc', t='script', label='orbital_merge_counts.py', src=E + 'orbital_merge_counts.py', run='python orbital_merge_counts.py',
         desc='Compile-only: spin-sector two-qubit gates of the H26-H50 dLUCJ circuits with and without the ffsim orbital-rotation merge (Discussion).'),
    dict(id='d_omc', t='data', label='orbital_merge_counts.csv', path=E + 'manuscript_data/orbital_merge_counts.csv', match=EXP + r'orbital_merge_counts\.csv$',
         desc='g_production, g_unmerged, g_merged, saved per chain; quoted by hand in the Discussion.'),
    dict(id='g_v2ls', t='script', label='v2_log_stats.py', src=E + 'v2_log_stats.py', run='python v2_log_stats.py',
         desc='Parses the v2 and v3 (signed dLUCJ counts) Fulqrum job logs: per run, the minimum, mean and standard deviation of the K final-iteration '
              'batch energies and the number of determinants RAMPS selected for diagonalization; checks the minimum against the v2/v3 JSON. '
              'Column version says which. Uniform-control logs (v2_UNIFORM_*) are not parsed; their dimensions are in uniform_control_dims.csv.'),
    dict(id='g_md', t='script', label='manuscript_data.py', src=E + 'manuscript_data.py', run='python manuscript_data.py',
         desc='Collects the SQD energy files of the valid runs, attaches E_HF and the three references from classical_refs.csv (E_ref = best classical, lowest of CASCI, HCI over all thresholds, DMRG at the largest M; E_HCI; E_DMRG) and computes the recovered '
              'fraction, for two shot-count campaigns side by side (chains.csv keeps both, tagged by the shots column): the original 8×10⁴-shot '
              'baseline (LUCJ ibm_quebec, or ibm_pittsburgh for H₂/H₁₀/H₁₈/undecacene; dLUCJ ibm_pittsburgh), and a 1×10⁶-shot campaign added '
              '2026-10 (LUCJ ibm_pittsburgh for every system; dLUCJ ibm_pittsburgh or ibm_aachen) run to push batch-count/subspace-size further '
              'toward chemical accuracy than 80k shots could reach. Also writes chains_v2.csv, the same table from the batch-overwrite-fixed '
              'reprocessing (*_v2_energy_*.json from repostprocess_v2.py); chains.csv stays the figure input until the v2 campaign is complete.',
         flags=[('hand', 'As of 2026-10-30 Table S7 (circuit_tables.py) and the text macros (manuscript_numbers.py) read chains_v2.csv with '
                         'both shot budgets, and Table S8 (counts_diagnostics.py) has 8×10⁴ and 10⁶ rows; Fig. 3 still reads the pre-fix chains.csv '
                         'and must be regenerated from chains_v2.csv once the v2 campaign is complete.')]),
    dict(id='g_dc', t='script', label='diatomic_control.py', src=E + 'diatomic_control.py', run='python diatomic_control.py 10',
         desc='Per diatomic case: exact spin-adapted FCI from the aachen FCIDUMP, the full-space solver ceiling, the hardware PySCF SQD energies, and an SQD '
              'run on uniformly random bitstrings (same number of unique strings as the LUCJ counts). Slow; 10 workers.'),
    dict(id='g_ds', t='script', label='diatomic_solvers.py', src=E + 'diatomic_solvers.py', run='python diatomic_solvers.py'),
    dict(id='g_cd', t='script', label='counts_diagnostics.py', src=E + 'counts_diagnostics.py', run='python counts_diagnostics.py',
         desc='collect() analyses the 8×10⁴- and 10⁶-shot counts files (dLUCJ from the signed counts since 2026-12-22, LUCJ quebec/pittsburgh): '
              'valid-shot fraction, excitation levels, closest valid string to HF (min_excitation, _pos for positive weight, _nz for nonzero weight), '
              'single and same-spin double excitations of the HF determinant found; column counts_file names the file read. '
              'Also imported as a module for BACKEND and analyze().'),
    dict(id='g_nwm', t='script', label='negative_weight_modes.py', src=E + 'negative_weight_modes.py',
         run='OMP_NUM_THREADS=1 python negative_weight_modes.py --spb 10 20 50 --seeds 0 1 2 --jobs 8   # --data <checkout> when the counts live elsewhere',
         desc='SQD (qiskit-addon-sqd loop, PySCF solver) on the signed diatomic dLUCJ counts with each negative-weight mapping of generallucj.quasi_to_probabilities plus uniform weights.'),
    dict(id='g_qnw', t='script', label='qpd_negative_weight.py', src=E + 'qpd_negative_weight.py',
         run='python qpd_negative_weight.py   # --data <experiments dir> when the counts live in another checkout',
         desc='Per dLUCJ counts file (chains/acenes 8×10⁴ and 10⁶, diatomics 10⁴): share of distinct strings with negative QPD weight, share of '
              'the absolute weight on them (the mass PostprocessFulqrum clips), and the same share predicted from the QPD coefficients in the '
              'meta json. They agree exactly from H₂₆ on and for the polyacenes, where every shot gives a new string.'),
    dict(id='g_ce', t='script', label='compile_energies.py', src=E + 'compile_energies.py', run='python compile_energies.py --write',
         desc='Builds the classical reference sheets from the per-molecule Energy.csv and dmrg_Energy.csv files, and the legacy best_*.xlsx / '
              'updated_*_postprocessed_diatomics.xlsx sheets from the SQD energy files. Dry run without --write.'),
    dict(id='g_cbl', t='script', label='check_backend_limits.py', src=E + 'check_backend_limits.py', run='python check_backend_limits.py   # needs IBM credentials',
         desc='Read-only query of IBM job metrics: measured QPU time and shots/s of the existing 80k-shot runs.'),
    dict(id='g_pfc', t='script', label='postprocess_fulqrum_cluster.py', src=E + 'postprocess_fulqrum_cluster.py',
         run='N_SHOTS=80000 python postprocess_fulqrum_cluster.py; bash submit_reruns.sh',
         desc='Writes SLURM inputs and rerun_manifest.txt for Fulqrum SQD on the cluster; the jobs write the 80000_* energy files.'),
    dict(id='g_pdice', t='script', label='postprocess_dice.py', src=E + 'postprocess_dice.py',
         desc='Dice-solver SQD job generation for the ibm_quebec runs (10⁴ shots). Also reads best_Hchains.xlsx and GMJ_*.csv to choose reruns.'),
    dict(id='nb_plf', t='nb', label='postprocess_local_fulqrum.ipynb', src=E + 'postprocess_local_fulqrum.ipynb',
         desc='Local Fulqrum SQD of the ibm_quebec 10⁴-shot chain runs at several samples-per-batch settings.'),
    dict(id='g_phl', t='script', label='PostprocessHenicosaceneLocal.py', src=E + 'PostprocessHenicosaceneLocal.py', desc='Local Fulqrum SQD for henicosacene dLUCJ counts.'),
    dict(id='nb_pf', t='nb', label='PostprocessFulqrum.ipynb', src=E + 'PostprocessFulqrum.ipynb',
         desc='SQD post-processing of the diatomic runs at 10000 spb, 10 iterations, 15 batches; writes 10000_*_energy_…_{solver}.txt.',
         flags=[('inferred', 'The committed notebook shows the _dice variant; the _pyscf and _fulqrum files match its naming and were presumably written '
                             'with the solver switched.')]),
    dict(id='nb_hwd', t='nb', label='HardwareRuns.ipynb', src=E + 'HardwareRuns.ipynb',
         desc='dLUCJ diatomics on ibm_aachen, n_shots = 10,000 (file prefix 10000_). Writes counts, metadata and FCIDUMP through dlucj.generallucj.'),
    dict(id='nb_run', t='nb', label='run_experiments_new.ipynb', src=E + 'run_experiments_new.ipynb',
         desc='Original LUCJ runs on ibm_quebec, 10⁴ shots, no shot prefix: diatomics (L1, L3), H chains and acenes. Exported as run_experiments_new.py.'),
    dict(id='nb_hwc', t='nb', label='HardwareRunsHchains.ipynb', src=E + 'HardwareRunsHchains.ipynb',
         desc='80,000-shot H-chain runs (file prefix 80000_), backend ibm_pittsburgh for dLUCJ.',
         flags=[('inferred', 'The 80000_ LUCJ ibm_quebec counts carry the same naming; no committed notebook sets backend_name = "ibm_quebec" with '
                             '80k shots, so which cell produced them is not recorded.')]),
    dict(id='nb_hwa', t='nb', label='HardwareRunsPolyacenes.ipynb', src=E + 'HardwareRunsPolyacenes.ipynb',
         desc='80,000-shot polyacene runs on ibm_pittsburgh (also exported as HardwareRunsPolyacenes.py).'),
    dict(id='nb_latex', t='nb', label='LaTexTables.ipynb', src=E + 'LaTexTables.ipynb',
         desc='Prints LaTeX for the electronic-structure tables from the parameter sheets (and older metadata tables from compiled_*_metadeta.xlsx).'),
    dict(id='nb_hci', t='nb', label='HCIAnalysis.ipynb', src=E + 'HCIAnalysis.ipynb',
         desc='Exploratory analysis of the chain results vs HCI/DMRG and the shot-scaling study; can also rewrite counts_diagnostics.csv.'),
    dict(id='g_rh', t='script', label='run_hchains.py', src='classical_data/run_hchains.py', desc='HF, CASCI (where feasible) and HCI for each chain/basis via dlucj.classical; writes Energy.csv per system.'),
    dict(id='g_ra', t='script', label='run_nacenes.py', src='classical_data/run_nacenes.py', desc='Same as run_hchains.py for the polyacenes.'),
    dict(id='nb_dmrg', t='nb', label='dmrgscf.ipynb', src='classical_data/dmrgscf.ipynb', desc='DMRG reference energies (block2 through dlucj.classical); writes dmrg_Energy.csv per system.'),

    # ---------------------------------------------------------------- libraries
    dict(id='l_style', t='lib', label='uoft_style.py', src=E + 'uoft_style.py', desc='UofT palette, Nature column widths, rcParams and save() used by every manuscript figure.'),
    dict(id='l_gen', t='lib', label='dlucj/generallucj.py', src='dlucj/generallucj.py',
         desc='LUCJ class: builds the (d)LUCJ circuits, submits them, and writes <run>_FCIDUMP, _meta.json, _job_metadata.json (labelled job ids, settings, versions) and _counts.npz. '
              'Since 2026-12-01 dLUCJ runs also write _raw_registers_alpha/_beta.npz (observable + qpd bits per subexperiment) and _signed_counts.npz '
              '(per-shot QPD sign restored; the SQD input). dLUCJ _counts.npz stays the legacy unsigned recombination. Also the SQD post-processing entry point.'),
    dict(id='l_sqdin', t='lib', label='dlucj/sqd_inputs.py', src='dlucj/sqd_inputs.py',
         desc='Input/output names for re-post-processing a saved run: signed counts for dLUCJ (never the legacy counts.npz), '
              'the saved FCIDUMP, and the v3 result tag. Used by every SQD rerun driver.'),
    dict(id='l_cls', t='lib', label='dlucj/classical.py', src='dlucj/classical.py', desc='Classical reference methods (HF, CASCI, HCI, DMRG) used by the classical_data scripts.'),

    # ---------------------------------------------------------------- derived data
    dict(id='d_dia', t='data', label='diatomics.csv', path=E + 'manuscript_data/diatomics.csv', match=EXP + r'diatomics\.csv$',
         desc='One row per diatomic case: E_FCI, E_ceiling, E_LUCJ, E_dLUCJ, E_random, subspace sizes, fci_dim, ms2.'),
    dict(id='d_dsol', t='data', label='diatomic_solvers.csv', path=E + 'manuscript_data/diatomic_solvers.csv', match=EXP + r'diatomic_solvers\.csv$',
         desc='One row per case × method × solver with E − E_FCI in mEh.'),
    dict(id='d_chains', t='data', label='chains.csv', path=E + 'manuscript_data/chains.csv', match=EXP + r'chains\.csv$',
         desc='Every valid chain/acene SQD energy with its settings (spb, maxiter, batches), E_HF, E_ref, reference source and recovered fraction.'),
    dict(id='d_cdiag', t='data', label='counts_diagnostics.csv', path=E + 'counts_diagnostics.csv', match=r'counts_diagnostics\.csv$',
         desc='Per counts file: valid_shots_pct, valid_random_pct, mean_excitation, singles/doubles found.'),
    dict(id='d_nwm', t='data', label='negative_weight_modes.csv', path=E + 'manuscript_data/negative_weight_modes.csv', match=EXP + r'negative_weight_modes\.csv$',
         desc='One row per molecule/basis/L/spb/seed/mode: E, E_FCI, E_ceiling, err_mEh, dim, fci_dim, strings measured/kept.'),
    dict(id='o_tnw', t='out', label='tab_negative_weight_modes.tex', path=E + 'manuscript_tables/tab_negative_weight_modes.tex', match=r'tab_negative_weight_modes\.tex$'),
    dict(id='d_qnw', t='data', label='qpd_negative_weight.csv', path=E + 'manuscript_data/qpd_negative_weight.csv', match=EXP + r'qpd_negative_weight\.csv$',
         desc='One row per dLUCJ run: neg_strings_pct, neg_abs_weight_pct, neg_abs_weight_qpd_pct, distinct_per_shot, kappa. '
              'Source of the H₃₄ STO-3G "45–51% of the distinct strings, 8.3% of the absolute weight" sentence in Methods.'),
    dict(id='d_chains_v2', t='data', label='chains_v2.csv', path=E + 'manuscript_data/chains_v2.csv', match=EXP + r'chains_v2\.csv$',
         desc='chains.csv columns, from the batch-overwrite-fixed (v2) energies; read by Table S7 and the text macros.'),
    dict(id='d_v2stats', t='data', label='v2_log_stats.csv', path=E + 'manuscript_data/v2_log_stats.csv', match=EXP + r'v2_log_stats\.csv$',
         desc='Per v2 run: E_min, E_mean, E_std over batches, dim_eff (RAMPS-selected determinants), iterations, last-iteration energy drop.'),
    dict(id='r_v2logs', t='raw', label='v2 Fulqrum job logs', path=E + 'v2_jobs/logs/<cluster>/v2_*', match=r'v2_jobs/logs/\*/v2_\*$'),
    dict(id='r_v3logs', t='raw', label='v3 Fulqrum job logs (signed dLUCJ counts)', path=E + 'v3_jobs/logs/<cluster>/v3_abs_*', match=r'v3_jobs/logs/\*/v3_abs_\*$',
         desc='Logs of the 2026-12 reruns from the signed dLUCJ counts (abs weights). Compare file sizes with the cluster copies before use: '
              'logs copied while a job was still running are truncated (18 such copies were replaced on 2026-12-22).'),
    dict(id='d_ans', t='data', label='ansatz_counts_tequila.csv', path=E + 'manuscript_data/ansatz_counts_tequila.csv', match=r'ansatz_counts_tequila\.csv$',
         desc='Tequila-compiled Jordan–Wigner gate, parameter and cut counts of UCCSD, UpCCGSD, SPA+GS and UpCCD (ansatz_gate_counts_tequila.py).'),
    dict(id='d_ref_h', t='data', label='hchains/energies.xlsx', path='classical_data/hchains/energies.xlsx', match=r'hchains/energies\.xlsx$',
         desc='Classical energies (HF, CASCI, SCI/HCI, DMRG) per chain and basis. manuscript_data.py takes the lowest of DMRG/CASCI/HCI as E_ref.'),
    dict(id='d_ref_a', t='data', label='nacenes/energies.xlsx', path='classical_data/nacenes/energies.xlsx', match=r'nacenes/energies\.xlsx$',
         desc='Classical energies for the polyacenes.'),

    # ---------------------------------------------------------------- hard-coded values
    dict(id='c_rate', t='const', label='3,121 shots/s', path=E + 'resource_scaling_tables.py (RATE)',
         desc='Median measured throughput of four ibm_pittsburgh dLUCJ runs, from check_backend_limits.py output. Typed into resource_scaling_tables.py.',
         flags=[('hardcoded', 'Copied by hand from check_backend_limits.py output.')]),

    # ---------------------------------------------------------------- per-run files
    dict(id='r_dq_counts', t='raw', label='Diatomic LUCJ counts (quebec)', path=E + '<mol>/<basis>/L{1,3}/<mol>_<basis>_L*_real_ibm_quebec_LUCJ_counts.npz',
         match=r'^(\*/){3}\*_\*_\*_real_ibm_quebec_LUCJ_counts\.npz$', desc='10⁴ shots, no prefix.'),
    dict(id='r_dq_meta', t='raw', label='Diatomic LUCJ metadata (quebec)', path=E + '<mol>/<basis>/L{1,3}/<mol>_<basis>_L*_real_ibm_quebec_LUCJ_meta.json',
         match=r'^(\*/){3}\*_\*_\*_real_ibm_quebec_LUCJ_meta\.json$'),
    dict(id='r_da_counts', t='raw', label='Diatomic dLUCJ counts (aachen)', path=E + '<mol>/<basis>/L{1,3}/10000_<mol>_<basis>_L*_real_ibm_aachen_dLUCJ_counts.npz',
         match=r'10000_.*aachen_dLUCJ_counts\.npz$|^aachen_dLUCJ_counts\.npz$'),
    dict(id='r_da_meta', t='raw', label='Diatomic dLUCJ metadata (aachen)', path=E + '<mol>/<basis>/L{1,3}/10000_<mol>_<basis>_L*_real_ibm_aachen_dLUCJ_meta.json',
         match=r'10000_.*aachen_dLUCJ_meta\.json$'),
    dict(id='r_da_fcid', t='raw', label='Diatomic FCIDUMPs (aachen)', path=E + '<mol>/<basis>/L{1,3}/10000_<mol>_<basis>_L*_real_ibm_aachen_dLUCJ_FCIDUMP',
         match=r'aachen_dLUCJ_FCIDUMP$', desc='Active-space Hamiltonian written by the hardware run for reproducibility (the circuits are built on the fly); diatomic_control.py computes the exact FCI from it.'),
    dict(id='r_d_energy', t='raw', label='Diatomic SQD energies, 3 solvers',
         path=E + '<mol>/<basis>/L*/10000_<mol>_<basis>_L*_real_{ibm_quebec_LUCJ,ibm_aachen_dLUCJ}_energy_10000spb_10maxiter_15batches_{pyscf,dice,fulqrum}.txt',
         match=r'10000spb_10maxiter_15batches_(\*|pyscf|dice|fulqrum)\.txt$|batches_dice\.txt$',
         desc='Line 5 is the subspace dimension and line 6 the energy. diatomic_control.py reads only _pyscf; diatomic_solvers.py reads all three.'),
    dict(id='r_c_counts_q4', t='raw', label='Chain LUCJ counts, 10⁴ (quebec)', path=E + '<name>/<basis>/L1/<name>_<basis>_L1_real_ibm_quebec_LUCJ_counts.npz',
         match=r'(^|/)\*_STO-3G_L1_real_ibm_quebec_LUCJ_counts\.npz$'),
    dict(id='r_c_counts_q8', t='raw', label='Chain LUCJ counts, 8×10⁴ (quebec)', path=E + '<name>/<basis>/L1/80000_<name>_<basis>_L1_real_ibm_quebec_LUCJ_counts.npz',
         match=r'80000_.*quebec_LUCJ_counts\.npz$'),
    dict(id='r_c_counts_p8', t='raw', label='Chain/acene dLUCJ counts, 8×10⁴ (pittsburgh)', path=E + '<name>/<basis>/L1/80000_<name>_<basis>_L1_real_ibm_pittsburgh_dLUCJ_counts.npz',
         match=r'80000_.*pittsburgh_dLUCJ_counts\.npz$'),
    dict(id='r_c_meta_q', t='raw', label='Chain LUCJ metadata (quebec)', path=E + '<name>/<basis>/L1/[80000_]<name>_<basis>_L1_real_ibm_quebec_LUCJ_meta.json',
         match=r'L1/(80000_)?\*_\*_L1_real_ibm_quebec_LUCJ_meta\.json$'),
    dict(id='r_c_meta_pl', t='raw', label='Chain/acene LUCJ metadata (pittsburgh)', path=E + '<name>/<basis>/L1/80000_<name>_<basis>_L1_real_ibm_pittsburgh_LUCJ_meta.json',
         match=r'pittsburgh_LUCJ_meta\.json$', desc='H₂, H₁₀, H₁₈ and undecacene, which have no 8×10⁴ ibm_quebec LUCJ run.'),
    dict(id='r_c_meta_p', t='raw', label='Chain/acene dLUCJ metadata (pittsburgh)', path=E + '<name>/<basis>/L1/80000_<name>_<basis>_L1_real_ibm_pittsburgh_dLUCJ_meta.json',
         match=r'pittsburgh_dLUCJ_meta\.json$',
         desc='two_qubit_count_alpha, overhead (κ²), cuts, coefficients (QPD subexperiments), shots_per_subcircuit.'),
    dict(id='r_c_fcid', t='raw', label='Chain/acene FCIDUMPs', path=E + '<name>/<basis>/L1/*_FCIDUMP', match=r'^(\*/)+\*FCIDUMP$',
         desc='counts_diagnostics.analyze() reads NORB/NELEC from the FCIDUMP next to each counts file.'),
    dict(id='r_signed', t='raw', label='Signed dLUCJ counts', path=E + '<name>/<basis>/L*/<shots>_<name>_<basis>_L*_real_<backend>_dLUCJ_signed_counts.npz',
         match=r'signed_counts\.npz$',
         desc='Per-shot QPD sign restored, beta|alpha strings in the right order; the SQD input for every dLUCJ run since 2026-12-01 '
              '(written by generallucj for new runs and by qpd_signed_recombine.py from the raw registers for older ones).'),
    dict(id='r_c_energy_v3', t='raw', label='SQD energies (v3, signed counts)',
         path=E + '<name>/<basis>/L*/<run>_v3[_<mode>]_energy_<spb>spb_<maxiter>maxiter_<batches>batches.json, <run>_v3[_<mode>]_energy_..._<solver>.txt',
         match=r'_v3(_\w+)?_energy_',
         desc='2026-12-01 reruns: signed dLUCJ counts, the FCIDUMP saved with the hardware run, sqd_seed=12345. '
              'Tag v3_<mode> when the result depends on the negative-weight mode (Fulqrum), plain v3 otherwise (PySCF/Dice).'),
    dict(id='r_c_energy_v2', t='raw', label='Chain/acene SQD energies (v2, batch-fixed)',
         path=E + '<name>/<basis>/L1/<shots>_<name>_<basis>_L1_real_<backend>_<method>_v2_energy_<spb>spb_<maxiter>maxiter_<batches>batches.json',
         match=r'v2_energy_\*spb_\*maxiter_\*batches\.json$',
         desc='JSON written by the v2 job scripts (repostprocess_v2.py): final_energy, final_subspace_dimension and the pre-fix old_final_energy.'),
    dict(id='r_c_energy', t='raw', label='Chain/acene SQD energies',
         path=E + '<name>/<basis>/L1/[<shots>_]<name>_<basis>_L1_real_<backend>_<method>_energy_<spb>spb_<maxiter>maxiter_<batches>batches.txt',
         match=r'energy_\*spb_\*maxiter_\*batches\.txt$|energy_\d+spb_\d+maxiter_\d+batches\.txt$|\*energy\*\.txt$',
         desc='Line 5 subspace dimension, line 6 energy. manuscript_data.py (updated 2026-10-16) keeps BOTH campaigns, tagged by the `shots` column: '
              '80000_ (quebec LUCJ, pittsburgh dLUCJ) and 1000000_ (pittsburgh LUCJ for every system; pittsburgh or aachen dLUCJ, whichever counts '
              'file exists). Fig. 3 (fig3() in manuscript_figures.py) still filters to shots==80_000 only -- the 1M series is collected into '
              'chains.csv but has no figure/table of its own yet; see g_md flag.',
         flags=[('inferred', 'Several post-processing routes wrote these files; which one wrote a given file is not recorded in the file.')]),
    dict(id='r_jobid', t='raw', label='IBM job ids', path=E + '<name>/<basis>/L*/[<shots>_]<name>_<basis>_L*_real_<backend>_<method>_jobid.txt',
         desc='One IBM Quantum job id per hardware run; check_backend_limits.py looks the jobs up to measure QPU time.'),
    dict(id='r_manifest', t='data', label='rerun_manifest.txt', path=E + 'rerun_manifest.txt', match=r'rerun_manifest\.txt$',
         desc='List of the SLURM post-processing jobs written by postprocess_fulqrum_cluster.py; submit_reruns.sh submits them.'),
    dict(id='r_cl_energy', t='raw', label='Classical Energy.csv', path='classical_data/{hchains,nacenes}/<basis>/<name>/Energy.csv', match=r'(^|/)Energy\.csv$',
         desc='HF, CASCI and HCI (SCI) energies per system.'),
    dict(id='r_cl_dmrg', t='raw', label='DMRG dmrg_Energy.csv', path='classical_data/{hchains,nacenes}/<basis>/<name>/dmrg_Energy.csv', match=r'dmrg(_fcidump)?_Energy(_rerun)?\.csv$'),

    # ---------------------------------------------------------------- hand-curated inputs
    dict(id='p_dia', t='param', label='updated_diatomics_parameters.xlsx', path=E + 'updated_diatomics_parameters.xlsx', match=r'updated_diatomics_parameters\.xlsx$',
         desc='structure, basis, symmetry, spin, charge, frozen core, active space for each diatomic.', flags=[('nowriter', 'Hand-curated: no script in the repo writes it.')]),
    dict(id='p_h2n', t='param', label='h2n_parameters.xlsx', path=E + 'h2n_parameters.xlsx', match=r'h2n_parameters\.xlsx$',
         desc='Geometry file, basis and active space for each hydrogen chain.', flags=[('nowriter', 'Hand-curated: no script in the repo writes it.')]),
    dict(id='p_acene', t='param', label='nacenes_parameters.xlsx', path=E + 'nacenes_parameters.xlsx', match=r'nacenes_parameters\.xlsx$',
         desc='Geometry file, basis and active space for each polyacene.', flags=[('nowriter', 'Hand-curated: no script in the repo writes it.')]),

    # ---------------------------------------------------------------- not used by the current manuscript
    dict(id='x_bestH', t='data', legacy=1, label='best_Hchains.xlsx', path=E + 'best_Hchains.xlsx', match=r'best_Hchains\.xlsx$',
         desc='Best SQD energy per chain/basis/method (80k runs). Read by PlotsHchains.ipynb and postprocess_dice.py.', flags=[('unused', 'Not read by any manuscript script.')]),
    dict(id='x_bestA', t='data', legacy=1, label='best_nacenes.xlsx', path=E + 'best_nacenes.xlsx', match=r'best_nacenes\.xlsx$',
         desc='Best SQD energy per acene vs HCI. Read by PlotsPolyacenes.ipynb.', flags=[('unused', 'Not read by any manuscript script.')]),
    dict(id='x_updia', t='data', label='updated_*_postprocessed_diatomics.xlsx', match=r'postprocessed_diatomics\.xlsx$',
         path=E + 'updated_{pyscf,dice,fulqrum,combined}_postprocessed_diatomics.xlsx, updated_postprocessed_diatomics.xlsx',
         desc='Diatomic SQD energies per solver collected from the energy files. PlotsDiatomics.ipynb reads updated_postprocessed_diatomics.xlsx (= PySCF).',
         flags=[('hand', 'Until 2026-12-22 Fig. 2 read updated_postprocessed_diatomics.xlsx (PySCF solver); it now reads updated_pyscf_postprocessed_diatomics_v3.xlsx. The CSV pipeline (diatomics.csv, diatomic_solvers.csv) feeds the text macros and SI tables.')]),
    dict(id='x_dref', t='data', label='diatomics/energies.xlsx', path='classical_data/diatomics/energies.xlsx', match=r'diatomics/energies\.xlsx$',
         desc='UHF/ROHF and DMRG energies for the diatomics.', flags=[('hand', 'Fig. 2 takes only its DMRG rows; HF, CASCI and HCI come from uhf_energies.xlsx.')]),
    dict(id='x_qd', t='raw', legacy=1, label='dLUCJ runs on ibm_quebec (not used)', match=r'ibm_quebec_dLUCJ_(counts\.npz|FCIDUMP|meta\.json)$',
         path=E + '<name>/<basis>/L*/<name>_<basis>_L*_real_ibm_quebec_dLUCJ_{counts.npz,FCIDUMP,meta.json}',
         flags=[('unused', 'Shots were divided by 2 instead of by the number of QPD subexperiments, so these runs are excluded (MANUSCRIPT_PIPELINE.md).')]),
    dict(id='x_uhf', t='data', label='diatomics/uhf_energies.xlsx', path='classical_data/diatomics/uhf_energies.xlsx', match=r'uhf_energies\.xlsx$',
         desc='UHF energies of the diatomics, merged into diatomics/energies.xlsx.', flags=[('hand', 'Fig. 2 reference rows HF (UHF), CASCI (UCASCI) and HCI (SCI).')]),
    dict(id='x_gmjcsv', t='data', legacy=1, label='GMJ_*.csv', path=E + 'GMJ_{hchains,undecacene,dodecacene}.csv', match=r'GMJ_\w+\.csv$',
         desc='Older result tables used to choose which runs to post-process again.', flags=[('unused', 'Not read by any manuscript script.')]),
    dict(id='x_so', t='data', label='sampling_overheads.xlsx', path=E + 'sampling_overheads.xlsx', match=r'sampling_overheads\.xlsx$',
         desc='κ² and circuit metadata of the dLUCJ runs the manuscript uses (aachen diatomics, pittsburgh 8×10⁴ chains/acenes); written by PlotsSamplingOverhead.ipynb.'),
    dict(id='x_cc', t='data', legacy=1, label='config_counts.csv', path=E + 'manuscript_data/config_counts.csv, config_counts_pairs.csv', match=r'config_counts(_pairs)?\.csv$',
         desc='Configuration counts per counts file (JCTC-style ConfigsVsActiveSpaces plots).',
         flags=[('unused', 'Written to manuscript_data/ but not used by a manuscript figure or table.')]),
    dict(id='x_cdep', t='data', legacy=1, label='compiled_depths.xlsx', path=E + 'compiled_depths.xlsx', match=r'compiled_depths\.xlsx$',
         flags=[('unused', 'Not read by any manuscript script.')]),
    dict(id='x_cmeta', t='data', legacy=1, label='compiled_{LUCJ,dLUCJ}_metadeta.xlsx', path=E + 'compiled_LUCJ_metadeta.xlsx, compiled_dLUCJ_metadeta.xlsx',
         match=r'compiled_d?LUCJ_metadeta\.xlsx$', desc='Older circuit-metadata sheets read by LaTexTables.ipynb.',
         flags=[('nowriter', 'No committed script writes these.'), ('unused', 'Tables S4/S5 now come from circuit_tables.py.')]),
    dict(id='x_h80', t='data', legacy=1, label='Hchain89kshots.xlsx', path=E + 'Hchain89kshots.xlsx', match=r'Hchain8\dkshots\.xlsx$', desc='Written by 80kShots.ipynb.',
         flags=[('unused', 'The committed file is named Hchain80kshots.xlsx; the notebook writes Hchain89kshots.xlsx (typo).')]),
    dict(id='x_gmj', t='out', legacy=1, label='GMJ_Figures/*.png', path=E + 'GMJ_Figures/', match=r'GMJ_[Ff]igures/|^SamplingOverhead_.*\.png$|^\*/.*ConfigsVsActiveSpaces|^\*/.*\.png$',
         desc='Earlier figure set (LogDevSCI*_boxplot, dLUCJ_vs_LUCJ_*, H2n_energies, nacene_energies, SamplingOverhead_*, …).',
         flags=[('unused', 'Except the Fig. 2 and Fig. 3 PNGs (own nodes), not in the current manuscript.')]),
    dict(id='nb_ph', t='nb', label='PlotsHchains.ipynb', src=E + 'PlotsHchains.ipynb'),
    dict(id='nb_pa', t='nb', legacy=1, label='PlotsPolyacenes.ipynb', src=E + 'PlotsPolyacenes.ipynb'),
    dict(id='nb_pd', t='nb', label='PlotsDiatomics.ipynb', src=E + 'PlotsDiatomics.ipynb'),
    dict(id='nb_pso', t='nb', label='PlotsSamplingOverhead.ipynb', src=E + 'PlotsSamplingOverhead.ipynb'),
    dict(id='nb_fnr', t='nb', legacy=1, label='FindNewRuns.ipynb', src=E + 'FindNewRuns.ipynb'),
    dict(id='nb_cbs', t='nb', legacy=1, label='compare_batch_size.ipynb', src=E + 'compare_batch_size.ipynb'),
    dict(id='nb_meta', t='nb', legacy=1, label='metadeta.ipynb', src=E + 'metadeta.ipynb'),
    dict(id='nb_80k', t='nb', legacy=1, label='80kShots.ipynb', src=E + '80kShots.ipynb'),
    dict(id='g_cc', t='script', legacy=1, label='config_counts.py', src=E + 'config_counts.py', run='python config_counts.py'),
]

EDGES = """
d_dia g_nwm; l_gen g_nwm; g_nwm d_nwm; g_nwm o_tnw; d_nwm o_tnw; o_tnw ts_nw
g_fig1 o_fig1; g_fig2 o_fig2; g_fig3 o_fig3; nb_pd o_gmj_dia; o_gmj_dia fig2; d_updia3 nb_pd; x_uhf nb_pd; x_dref nb_pd; d_dia nb_pd; d_helpers nb_pd; p_dia nb_pd; r_v2logs nb_pd; g_ce d_bestH2; g_ce d_bestA2; g_ce d_updia2; g_ce d_rc2; d_bestH3 nb_ph; d_rc3 nb_ph; d_ref_h nb_ph; d_helpers nb_ph; nb_ph o_gmj_h2n; nb_ph o_gmj_hsh; o_gmj_h2n sfig_chpar; nb_ph o_gmj_hvr; o_gmj_hvr fig3; nb_ph d_hvr; g_fig4 o_fig4; o_fig4 fig4
g_ed2 o_ed2; o_ed2 ed2; g_sfig o_sfig; nb_pd o_gmj_sfig; o_gmj_sfig sfig; d_dsol nb_pd; nb_pd o_gmj_dpar; o_gmj_dpar sfig_par; nb_pso o_gmj_ohd; o_gmj_ohd sfig_ohd; nb_pso o_gmj_ohs; o_gmj_ohs sfig_ohs; r_sacct g_rcost; g_rcost d_rcost; d_rcost nb_ph; nb_ph o_gmj_ecd; r_da_meta nb_pso; r_c_meta_p nb_pso; nb_pso x_so
l_style g_fig1; l_style g_fig2; l_style g_fig3; l_style g_fig4; l_style g_ed2; l_style g_sfig
m_circ g_fig1
d_dia g_fig2; d_dia g_ed2; d_chains g_fig3; d_dsol g_sfig
d_cdiag g_fig4; g_cd g_fig4; r_c_counts_p8 g_fig4
g_mn o_numbers; o_numbers text; o_macros text; o_macros tab1; r_c_meta_q tab1
d_dia g_mn; d_chains_v2 g_mn; d_v2stats g_mn; d_cdiag g_mn; g_cd g_mn; d_dsol g_mn; r_da_fcid g_mn
r_v2logs g_v2ls; r_c_energy_v2 g_v2ls; g_v2ls d_v2stats
r_c_meta_p g_omc; g_omc d_omc; d_omc text
r_da_meta g_ct_dia; r_dq_meta g_ct_dia; g_ct_dia o_tdc; o_tdc ts4
r_c_meta_p g_ct_ch; r_c_meta_q g_ct_ch; r_c_meta_pl g_ct_ch; g_ct_ch o_tcc; o_tcc ts5
d_chains_v2 g_ct_en; d_v2stats g_ct_en; d_crefs g_ct_en; g_ct_en o_tce; o_tce ts7
g_md d_crefs; d_chains_v2 g_ct_rg; d_crefs g_ct_rg; g_ct_rg o_trg; o_trg ts7b; d_crefs fig3
d_chains_v2 g_ct_en20; d_v2stats g_ct_en20; g_ct_en20 o_tce20; o_tce20 ts7
d_dia g_ct_ctl; g_ct_ctl o_tctl; o_tctl ts6; d_rc3 g_ct_rc; d_crefs g_ct_rc; d_crefs nb_ph; g_ct_rc o_trc; o_trc ts_rc
d_qcal g_lse; g_lse d_lse; d_lse g_ct_qc; r_c_fcid g_sd; g_sd d_sd; d_sd o_tsd; g_sd o_tsd; o_tsd ts_sd
g_qinv d_qinv; d_qinv g_qcal; g_qcal d_qcal; d_qcal g_ct_qc; r_c_meta_q g_ct_qc; r_c_meta_p g_ct_qc; g_ct_qc o_tqc; o_tqc ts_qc; d_qcal g_mn; r_c_meta_pl g_mn; r_c_meta_p g_mn
r_c_meta_p m_circ; r_c_meta_q m_circ; g_cd m_circ
d_cdiag g_rst_diag; g_cd g_rst_diag; g_rst_diag o_tdiag; o_tdiag ts8
d_ans g_rst_of; m_circ g_rst_of; g_rst_of o_tans; o_tans ts10
m_circ g_rst_mac; d_ans g_rst_mac; c_rate g_rst_mac; g_rst_mac o_macros
g_cbl c_rate; r_c_meta_p g_cbl
p_dia nb_latex; p_h2n nb_latex; p_acene nb_latex; nb_latex ts1; nb_latex ts2; nb_latex ts3; x_cmeta nb_latex
r_c_energy g_md; r_c_energy_v3 g_md; d_ref_h g_md; d_ref_a g_md; g_md d_chains; g_md d_chains_v2; r_c_energy_v2 g_md
r_da_fcid g_dc; r_da_counts g_dc; r_dq_counts g_dc; r_d_energy g_dc; g_dc d_dia
d_dia g_ds; r_d_energy g_ds; g_ds d_dsol
r_c_counts_p8 g_cd; r_c_counts_q8 g_cd; r_c_fcid g_cd; g_cd d_cdiag
nb_hci d_cdiag; g_cd nb_hci; d_ref_h nb_hci; d_ref_a nb_hci; r_c_energy nb_hci
r_cl_energy g_ce; r_cl_dmrg g_ce; g_ce d_ref_h; g_ce d_ref_a
p_h2n g_rh; l_cls g_rh; g_rh r_cl_energy; p_acene g_ra; l_cls g_ra; g_ra r_cl_energy
p_h2n nb_dmrg; p_acene nb_dmrg; l_cls nb_dmrg; nb_dmrg r_cl_dmrg
l_gen nb_hwd; p_dia nb_hwd; nb_hwd r_da_counts; nb_hwd r_da_meta; nb_hwd r_da_fcid
l_gen nb_run; p_dia nb_run; p_h2n nb_run; p_acene nb_run; nb_run r_dq_counts; nb_run r_dq_meta; nb_run r_c_counts_q4; nb_run r_c_meta_q; nb_run r_c_fcid
l_gen nb_hwc; p_h2n nb_hwc; nb_hwc r_c_counts_p8; nb_hwc r_c_counts_q8; nb_hwc r_c_meta_p; nb_hwc r_c_meta_q; nb_hwc r_c_fcid
l_gen nb_hwa; p_acene nb_hwa; nb_hwa r_c_counts_p8; nb_hwa r_c_meta_p; nb_hwa r_c_fcid
l_gen nb_pf; p_dia nb_pf; r_da_counts nb_pf; r_dq_counts nb_pf; r_da_fcid nb_pf; nb_pf r_d_energy
l_gen g_pfc; p_h2n g_pfc; p_acene g_pfc; r_c_counts_p8 g_pfc; r_c_counts_q8 g_pfc; r_c_fcid g_pfc; g_pfc r_c_energy_v3
l_sqdin g_pfc; r_signed g_pfc; g_ce d_bestH3; g_ce d_bestA3; g_ce d_updia3; g_ce d_rc3; r_c_energy_v3 g_ce; r_signed g_dc; r_v3logs g_v2ls
l_gen g_pdice; p_h2n g_pdice; r_c_counts_q4 g_pdice; r_c_fcid g_pdice; g_pdice r_c_energy
l_gen nb_plf; p_h2n nb_plf; r_c_counts_q4 nb_plf; r_c_fcid nb_plf; nb_plf r_c_energy
l_gen g_phl; p_acene g_phl; r_c_counts_p8 g_phl; r_c_fcid g_phl; g_phl r_c_energy
g_ce x_bestH; g_ce x_bestA; g_ce x_updia; g_ce x_dref; r_c_energy g_ce; r_d_energy g_ce; r_cl_dmrg x_dref
nb_cbs x_bestH; nb_cbs x_bestA; r_c_energy nb_cbs; d_ref_h nb_cbs
nb_fnr x_updia; r_d_energy nb_fnr
x_bestH nb_ph; d_ref_h nb_ph; nb_ph x_gmj; x_bestA nb_pa; d_ref_a nb_pa; nb_pa x_gmj
d_updia3 nb_pd; x_dref nb_pd; p_dia nb_pd; nb_pd x_gmj
r_c_meta_p nb_pso; r_da_meta nb_pso; nb_pso x_so; nb_pso x_gmj
r_c_meta_p nb_meta; r_da_meta nb_meta; nb_meta x_cdep
r_c_energy nb_80k; d_ref_h nb_80k; d_ref_a nb_80k; nb_80k x_h80
r_c_counts_q4 g_cc; r_c_counts_p8 g_cc; r_dq_counts g_cc; r_da_counts g_cc; g_cc x_cc
p_dia nb_dmrg; r_c_meta_p g_cd; r_jobid g_cbl; nb_hwd r_jobid; nb_run r_jobid; nb_hwc r_jobid; nb_hwa r_jobid; g_pfc r_manifest
p_h2n nb_hwd; p_acene nb_hwd; p_dia nb_hwc; p_acene nb_hwc; p_dia nb_hwa; p_h2n nb_hwa
p_h2n nb_pf; p_acene nb_pf; p_acene g_pdice; p_dia g_pfc; p_dia nb_plf; p_acene nb_plf
nb_run x_qd; x_qd nb_plf; x_uhf g_ce; x_gmjcsv g_pdice
r_signed g_qnw; r_c_meta_p g_qnw; r_da_meta g_qnw; g_qnw d_qnw; d_qnw g_mn
"""

# Shown next to the edge in the detail panel.
EDGE_NOTES = {
    'r_c_meta_q tab1': 'g = 9,548 (H₅₀ LUCJ), typed in by hand',
    'g_cd g_fig4': 'import: BACKEND', 'g_cd g_mn': 'import: BACKEND', 'g_cd g_rst_diag': 'import: BACKEND', 'g_cd m_circ': 'import: BACKEND',
    'r_d_energy g_dc': '_pyscf files only', 'r_c_counts_p8 g_fig4': 'H₂₆ and H₄₂ STO-3G (panel c)',
    'r_c_meta_p m_circ': '80000_*_STO-3G only', 'r_c_meta_q m_circ': '80000_*_STO-3G LUCJ only (g_lucj)',
    'nb_hci d_cdiag': 'can also rewrite this file', 'nb_hwc r_c_counts_q8': 'provenance not recorded',
    'r_c_energy g_md': '8×10⁴ only: quebec LUCJ (pittsburgh for H₂/H₁₀/H₁₈/undecacene), pittsburgh dLUCJ',
}

# Edges the scan cannot confirm from file names in the code; they are not reported as missing.
INDIRECT = """
r_da_meta nb_pso; r_c_meta_p nb_pso
m_circ g_rst_of; m_circ g_rst_mac; d_ans g_rst_mac
d_ans g_rst_of; d_cdiag g_rst_diag
r_v2logs g_v2ls
nb_hwd r_da_meta; nb_run r_dq_meta; nb_run r_c_meta_q; nb_hwc r_c_meta_p; nb_hwc r_c_meta_q; nb_hwa r_c_meta_p
nb_hwd r_jobid; nb_run r_jobid; nb_hwc r_jobid; nb_hwa r_jobid; r_c_meta_p g_cbl; r_jobid g_cbl
l_cls g_rh; g_rh r_cl_energy; l_cls g_ra; g_ra r_cl_energy
r_c_counts_p8 g_pfc; r_c_counts_q8 g_pfc; r_c_fcid g_pfc; r_c_counts_q4 g_pdice; r_c_fcid g_pdice
g_pfc r_c_energy_v3; r_signed g_pfc; r_c_energy_v3 g_ce
r_c_meta_p g_qnw; r_da_meta g_qnw; r_signed g_qnw
r_v3logs g_v2ls
"""
# Metadata, job ids and FCIDUMPs are written inside dlucj.generallucj.initlucj(); run_hchains.py / run_nacenes.py and the
# post-processing scripts put their file names inside generated job-script templates, which the scan does not read.

# Dependencies found in the code that were reviewed and left out of EDGES: (code node, regex on the file path or label, why).
IGNORE_NEW = [
    ('g_pdice', r'best_Hchains', 'only used to pick reruns; an edge would make a loop through compile_energies.py'),
    ('nb_plf', r'best_Hchains', 'only used to pick reruns; an edge would make a loop through compile_energies.py'),
    ('nb_pf', r'Chain/acene SQD energies', 'the notebook also writes un-suffixed diatomic energy files that the manuscript does not use'),
    ('g_cd', r'^FCIDUMP', 'a label string, not a file'),
    ('g_cbl', r'jobid\.txt', 'covered by the IBM job ids node'),
    ('g_ds', r'v2 Fulqrum job logs', 'the v2_*.json energy literals overlap the extension-less log glob; diatomic_solvers.py reads no logs'),
]
