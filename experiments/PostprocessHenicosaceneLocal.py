#!/usr/bin/env python
# coding: utf-8
"""
Local Fulqrum SQD postprocessing of the henicosacene (largest n-acene, 86 active orbitals) dLUCJ
hardware counts. Mirrors the cluster template in postprocess_fulqrum_cluster.py, but reuses the
existing FCIDUMP and takes the SQD settings from the command line so a small smoke test can be run
before the production settings (20000 spb, 10 maxiter, 10/15/20 batches).

    python PostprocessHenicosaceneLocal.py --shots 1000000 --spb 2000 --maxiter 1 --batches 1
"""

import argparse
import os

import pandas as pd

from dlucj.generallucj import LUCJ


parser = argparse.ArgumentParser()
parser.add_argument("--shots", type=int, default=1_000_000)
parser.add_argument("--basis", default="STO-3G")
parser.add_argument("--backend", default="ibm_pittsburgh")
parser.add_argument("--spb", type=int, default=20000, help="samples (half strings) per batch")
parser.add_argument("--maxiter", type=int, default=10)
parser.add_argument("--batches", type=int, default=10)
args = parser.parse_args()

data_cols = ['structure', 'basis', 'sym', 'spin_sq', 'charge', 'n_froz', 'active_space']
n_acene_params = pd.read_excel("nacenes_parameters.xlsx", index_col=0)[data_cols]
row = n_acene_params[
    n_acene_params['structure'].str.contains('henicosacene')
    & (n_acene_params['basis'] == args.basis)
]
assert len(row) == 1, f"expected exactly one henicosacene/{args.basis} row, found {len(row)}"
rowdict = row.iloc[0].to_dict()

structure = str(rowdict['structure'])
name = os.path.basename(structure).replace(".xyz", "")
layers = 1
path = os.path.join(name, args.basis, f"L{layers}")
stem = f"{args.shots}_{name}_{args.basis}_L{layers}_real_{args.backend}_dLUCJ"
counts = os.path.join(path, f"{stem}_counts.npz")
fcidump = os.path.join(path, f"{stem}_FCIDUMP")
save_energy = os.path.join(
    path, f"{stem}_energy_{args.spb}spb_{args.maxiter}maxiter_{args.batches}batches.txt"
)
for f in (counts, fcidump):
    if not os.path.exists(f):
        raise FileNotFoundError(f)

initlucj = LUCJ(structure,
                args.basis,
                str(rowdict['sym']),
                n_froz=int(rowdict['n_froz']),
                active_space=eval(rowdict['active_space']),
                n_electrons=None,
                n_orbitals=None,
                spin_sq=int(rowdict['spin_sq']),
                charge=int(rowdict['charge']),
                pattern='alltoall',
                layers=layers,
                device='real',
                shots=args.shots,
                optimization_level=3,
                channel='ibm_quantum_platform',
                instance=os.environ.get("IBM_QUANTUM_INSTANCE"),
                distributed=True,
                backend_name=args.backend,
                samples_per_batch=args.spb,
                max_iterations=args.maxiter,
                num_batches=args.batches,
                max_cycle=200,
                save_molden=False,
                n_jobs=os.cpu_count(),
                verbose=True)

print(name, args.basis, stem, f"spb={args.spb} maxiter={args.maxiter} batches={args.batches}")
finalE, subspace_dimension = initlucj(runjobs=False, postprocess=True, bitarraypath=counts,
                                      fcidump_file=fcidump, usefulqrum=True)
print(f"Final energy: {finalE}  subspace dimension: {subspace_dimension}")
with open(save_energy, 'w') as f:
    for i in name, args.basis, True, layers, subspace_dimension, finalE:
        f.writelines(f"{i}\n")
