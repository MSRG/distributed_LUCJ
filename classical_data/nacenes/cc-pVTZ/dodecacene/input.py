from dlucj.classical import run_classical

structure = "../../../../experiments/./molecules/n_acenes/dodecacene.xyz"
basis = "cc-pVTZ"
active_space = range(139,189)
sym = "D2h"
spin_sq = 0
charge = 0
n_froz = 139

run_classical(structure, basis, active_space, sym, spin_sq, charge, n_froz)
