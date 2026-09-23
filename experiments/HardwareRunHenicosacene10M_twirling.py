#!/usr/bin/env python
# coding: utf-8
"""
Run dLUCJ on henicosacene (our largest n-acene, 86 active orbitals) on real IBM hardware
with 10,000,000 shots and measurement twirling enabled as an error-mitigation option.

Caveat (see resource_scaling_tables.py / MANUSCRIPT_PIPELINE.md): per the manuscript's own
shot-scaling model, henicosacene's required device-shot count to see a clean hardware signal
is ~1e23-1e35 given today's per-gate error rates. 10M shots (14+ orders of magnitude short)
will not surface real correlation signal -- this run is a noise-floor / twirling-plumbing
check, not an expected-to-converge energy calculation. See PlotsPolyacenes.ipynb /
HardwareRunsPolyacenes.py for the full n-acene sweep this was adapted from.
"""

import os
from itertools import product
from glob import glob
from shutil import move

import pandas as pd

from dlucj.generallucj import LUCJ


# ---------------------------------------------------------------------------------------------- config
N_SHOTS = 10_000_000
BASIS = 'STO-3G'                 # matches every prior henicosacene dLUCJ run in this repo
BACKEND_NAME = 'ibm_pittsburgh'  # matches prior dLUCJ (distributed) runs; LUCJ (monolithic) used ibm_quebec
ENABLE_MEASURE_TWIRLING = True

data_cols = ['structure', 'basis', 'sym', 'spin_sq', 'charge', 'n_froz', 'active_space']


# ---------------------------------------------------------------------------------------------- select henicosacene only
n_acene_params = pd.read_excel("nacenes_parameters.xlsx", index_col=0)[data_cols]
n_acene_params['structure'] = n_acene_params['structure'].str.removeprefix('./')

run_row = n_acene_params[
    n_acene_params['structure'].str.contains('henicosacene', case=False)
    & (n_acene_params['basis'] == BASIS)
]
assert len(run_row) == 1, f"expected exactly one henicosacene/{BASIS} row, found {len(run_row)}"


# ---------------------------------------------------------------------------------------------- run
for _, row in run_row.iterrows():

    rowdict = row.to_dict()
    structure = str(rowdict['structure'])
    basis = str(rowdict['basis'])
    sym = str(rowdict['sym'])
    spin_sq = int(rowdict['spin_sq'])
    charge = int(rowdict['charge'])
    n_froz = int(rowdict['n_froz'])
    active_space = eval(rowdict['active_space'])
    name = os.path.basename(structure).replace(".xyz", "")

    name_basis_path = os.path.join(name, basis)
    os.makedirs(name_basis_path, exist_ok=True)

    # dLUCJ (distributed) only, L=1 -- matches every prior henicosacene run
    for distributed, layers in product([True], [1]):
        name_basis_layer_path = os.path.join(name_basis_path, f"L{layers}")
        os.makedirs(name_basis_layer_path, exist_ok=True)
        print(f"distributed={distributed}, layers={layers}, shots={N_SHOTS:,}, "
              f"twirling={ENABLE_MEASURE_TWIRLING}")

        suffix = "dLUCJ" if distributed else "LUCJ"
        pattern = 'alltoall' if distributed else 'heavyhex'

        # Glob pattern matching any backend, for this exact shot count
        search_pattern = os.path.join(
            name_basis_layer_path,
            f"{N_SHOTS}_{name}_{basis}_L{layers}_real_*_{suffix}_counts.npz"
        )
        cwd_search_pattern = f"{N_SHOTS}_{name}_{basis}_L{layers}_real_*_{suffix}_counts.npz"
        existing_files = glob(search_pattern) + glob(cwd_search_pattern)

        if existing_files:
            print(f"Counts file already exists ({existing_files[0]}), skipping execution.")
            continue

        print(f"No existing counts file found matching pattern '{search_pattern}'... running")

        initlucj = LUCJ(
            structure,
            basis,
            sym,
            n_froz=n_froz,
            active_space=active_space,
            n_electrons=None,
            n_orbitals=None,
            spin_sq=spin_sq,
            charge=charge,
            pattern=pattern,
            layers=layers,
            device='real',
            shots=N_SHOTS,
            optimization_level=3,
            token=os.environ["IBM_QUANTUM_TOKEN"],
            channel='ibm_quantum_platform',
            instance=os.environ.get("IBM_QUANTUM_INSTANCE"),
            distributed=distributed,
            backend_name=BACKEND_NAME,
            samples_per_batch=5000,
            max_iterations=10,
            num_batches=5,
            save_molden=False,
            enable_measure_twirling=ENABLE_MEASURE_TWIRLING,
            verbose=True,
        )

        general_name = initlucj(runjobs=True, postprocess=False)
        for f in glob(f"*{general_name}*"):
            try:
                move(f, name_basis_layer_path)
            except Exception:
                print(f"{f} is in the directory already")
