# Devices
- [ ] state-vector
- [ ] noisy
- [ ] real

# Shots
- [ ] 10$^{2n}$, in intervals n=1,2,3,4

# SQD options
- [ ] `iterations`

# Eigenstate solver options
- [ ] `n_batches`
- [ ] `samples_per_batch`
- [ ] `max_davidson_cycles`

# Molecules
- [ ] H$_{2n}$ chains
- [ ] Diatomics
- [ ] n-acenes
- [ ] ?



# GMJ TO-DO
# To-Do list 
- [ ] Code review, clean, and refactoring
- [ ] Desired output output from runs:
    - [ ] Circuit depth
    - [ ] Number of qubits
    - [ ] Number of two-qubit gates
    - [ ] Two-qubit gate depth
    - [ ] Sampling overhead
    - [ ] Number of circuit cuts
    - [ ] If lowest cost cut was found
    - [ ] Basis set
    - [ ] Layers
    - [ ] Active space
    - [ ] Frozen orbitals
    - [ ] Charge
    - [ ] Spin
    - [ ] Shots
    - [ ] Optimization level
    - [ ] Device
    - [ ] Symmetry
    - [ ] Structure name
    - [ ] Post-processing parameters
        - [ ] iterations
        - [ ] n_batches
        - [ ] samples_per_batch
        - [ ] max_davidson_cycles
    - [ ] Energies history (e_hist)
    - [ ] Spin history (s_hist)
    - [ ] Occupation history (occupancy_hist)
    - [ ] Distributed
        - [ ]  Statistics about circuit alpha-circuit, beta-circuit, and total
    - [ ] Layout
- [ ] Keep labels as CASSCF, CASCI, SCF, or FCI. No "exact energy"
- [ ] Examples:
    - [ ] Diatomics
    - [ ] H-chains
    - [ ] 

Example on how to get circuit depth, gate counts, and two-qubit gate depth:
```python3
print(isa_circuit.depth()): 325
print(dict(isa_circuit.count_ops())): {'rz': 2432, 'sx': 2155, 'ecr': 730, 'x': 90, 'measure': 32, 'barrier': 1}
print(isa_circuit.depth(lambda instr: len(instr.qubits)==2)): 74
```

Test against: [Improving energy estimation of a chemistry Hamiltonian with SQD](https://learning.quantum.ibm.com/tutorial/improving-energy-estimation-of-a-fermionic-hamiltonian-with-sqd)
