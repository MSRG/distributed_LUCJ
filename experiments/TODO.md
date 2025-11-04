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

- [~] Code review, clean, and refactoring
  - [ ] Fix layout (Eagle R3 and Heron R2 layouts)

- [x] Desired output output from runs:
  - [x] Circuit depth
  - [x] Number of qubits
  - [x] Number of two-qubit gates
  - [x] Two-qubit gate depth
  - [x] Sampling overhead
  - [x] Number of circuit cuts
  - [x] If lowest cost cut was found
  - [x] Basis set
  - [x] Layers
  - [x] Active space
  - [x] Frozen orbitals
  - [x] Charge
  - [x] Spin
  - [x] Shots
  - [x] Optimization level
  - [x] Device
  - [x] Symmetry
  - [x] Structure name
  - [x] Post-processing parameters
    - [x] iterations
    - [x] n_batches
    - [x] samples_per_batch
    - [x] max_davidson_cycles
  - [x] Energies history (e_hist)
  - [x] Spin history (s_hist)
  - [x] Occupation history (occupancy_hist)
  - [x] Distributed
    - [x] Statistics about circuit alpha-circuit, beta-circuit, and total
  - [x] Layout
  - [x] Add the stats (if not added) Ibrahim would like
- [ ] Classical CASCI vs. LUCJ
- [ ] Examples for UTC:
  - [ ] Benzene (STO-6G, cc-pVDZ, cc-pVTZ) 
    - [ ] SingleQPU
      - [ ] Job
      - [ ] Post Process
    - [ ] LO
      - [ ] Job
      - [ ] Post Process
  - [ ] H26  (STO-6G, cc-pVDZ, cc-pVTZ) 
    - [ ] SingleQPU
      - [ ] Job
      - [ ] Post Process
    - [ ] LO
      - [ ] Job
      - [ ] Post Process
  - [ ] N2 (STO-6G, cc-pVDZ, cc-pVTZ) 
    - [ ] SingleQPU
      - [ ] Job
      - [ ] Post Process
    - [ ] LO
      - [ ] Job
      - [ ] Post Process
- [ ] Test qiskit's autolayout
- [ ] Parallelize post processing step [https://qiskit.github.io/qiskit-addon-sqd/tutorials/01_chemistry_hamiltonian.html](https://qiskit.github.io/qiskit-addon-sqd/tutorials/01_chemistry_hamiltonian.html)
  Example on how to get circuit depth, gate counts, and two-qubit gate depth:
  
  ```python3
  print(isa_circuit.depth()): 325
  print(dict(isa_circuit.count_ops())): {'rz': 2432, 'sx': 2155, 'ecr': 730, 'x': 90, 'measure': 32, 'barrier': 1}
  print(isa_circuit.depth(lambda instr: len(instr.qubits)==2)): 74
  ```

Test against: [Improving energy estimation of a chemistry Hamiltonian with SQD](https://learning.quantum.ibm.com/tutorial/improving-energy-estimation-of-a-fermionic-hamiltonian-with-sqd)
