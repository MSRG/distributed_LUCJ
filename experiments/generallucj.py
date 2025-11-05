import os
import numpy as np
import networkx as nx
import pyscf
import pyscf.cc
import pyscf.mcscf
from pyscf.tools import molden
import ffsim
import jax
import matplotlib.pyplot as plt
import json
from joblib import Parallel, delayed
from functools import partial

from qiskit import QuantumCircuit, QuantumRegister
from qiskit.primitives import StatevectorSampler, BitArray
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager

from qiskit_aer import AerSimulator

from qiskit_addon_sqd.counts import counts_to_arrays
from qiskit_addon_sqd.configuration_recovery import recover_configurations
from qiskit_addon_sqd.fermion import solve_fermion
from qiskit_addon_sqd.fermion import (
    SCIResult,
    diagonalize_fermionic_hamiltonian,
    solve_sci_batch,
)
from qiskit_addon_sqd.subsampling import postselect_and_subsample

from qiskit_ibm_runtime.fake_provider import FakeQuebec
from qiskit_ibm_runtime import QiskitRuntimeService, Batch
from qiskit_ibm_runtime import SamplerV2 as Sampler

from qiskit_addon_cutting.automated_cut_finding import (
    find_cuts,
    OptimizationParameters,
    DeviceConstraints,
)
from ibm_layout_finder import get_zigzag_physical_layout

from qiskit.converters import circuit_to_dag, dag_to_circuit

from qiskit_addon_cutting import partition_problem, generate_cutting_experiments, reconstruct_expectation_values

from qiskit.quantum_info import SparsePauliOp

class LUCJ:
    def __init__(self, structure, basisset, sym, n_froz = 0, active_space=None, 
                 n_electrons = None, n_orbitals=None, open_shell = False, 
                 spin_sq = 0, charge=0, pattern = 'heavyhex', layers = 1, 
                 save_molden = False, device = 'statevector', shots = 10_000, 
                 optimization_level = 3, channel='ibm_quantum',
                 instance='ibm-q/open/main', basis_gates = 'real', 
                 distributed=False, backend_name='default', shot_scaling=True, fractional_gates=False):
        # TODO: Implement use fractional gates
        """
        Initialize PySCF, ffsim, and Qiskit parameters
        
        Parameters
        ----------
        structure: str/list/array
            If type(structure)==str, this should be a path, but if it is a list or an array make it the xyz coords.
            
        basisset: str
            Basis set
            
        sym: str
            Point group
    
        n_froz: int
            Number of frozen orbitals
    
        active_space: list (default = None)
            Index of MOs in the active space. Default is the number of frozen orbitals to the total number of MOs
            
        open_shell: bool (default = False)
            Open-shell or closed-shell. Default is closed-shell.
            
        spin_sq: int (default = 0)
            Number of unpaired electrons 2S, default 2S=0, i.e. S=0
    
        charge: int (default = 0)
            Charge of the molecular system
            
        pattern: str/int (default = 'heavyhex')
            Pattern of the qubit layout. Options: 'heavyhex', 'alltoall', custom integer referring to the number of interaction terms
    
        layers: int (default = 1)
            Number of repeats of the LUCJ ansatz on the circuit
    
        save_molden: bool
            Save Molden file

        device: str (default = statevector)
            Choose statevector, fake, otherwise it's the real device

        shots: int (default = 10_000)
            Number of shots on the real or fake device

        optimization_level: int (default = 3)
            Optimization level passed to transpiler

        channel: str (default = 'ibm_quantum')
            Channel for qiskit-runtime

        instance: str (default = 'ibm-q/open/main')

        distributed: bool (default = False)
            Use distributed LUCJ
        """

        # PySCF arguments
        self.structure=structure
        self.basisset=basisset
        self.sym=sym
        self.n_froz=n_froz
        self.active_space = active_space
        self.n_electrons=n_electrons
        self.num_orbitals=n_orbitals
        self.open_shell=open_shell
        self.spin_sq=spin_sq
        self.charge=charge
        self.save_molden=save_molden
        self.shot_scaling = shot_scaling

        # ffsim arguments
        self.pattern=pattern
        self.layers=layers

        # qiskit arguments
        self.device=device
        self.shots=shots
        self.optimization_level=optimization_level
        self.channel=channel
        self.instance=instance
        self.distributed=distributed
        self.backend_name = backend_name

    def toJSON(self): 
        return {
            'structure': self.structure,
            'basisset': self.basisset,
            'sym': self.sym,
            'n_froz': int(self.n_froz),
            'n_electrons': int(self.n_electrons),
            'n_orbitals': int(self.num_orbitals),
            'active_space': list(self.active_space),
            'open_shell': bool(self.open_shell),
            'spin_sq': int(self.spin_sq),
            'charge': int(self.charge),
            'save_molden': bool(self.save_molden),
            'pattern': self.pattern,
            'layers': int(self.layers),
            'device': self.device,
            'shots': int(self.shots),
            'optimization_level': int(self.optimization_level),
            'channel': self.channel,
            'instance': self.instance,
            'distributed': bool(self.distributed),
            'num_elec_a': int(self.num_elec_a),
            'num_elec_b': int(self.num_elec_b),
        }
    
    def quicksetup(self, args):
        for key, value in args:
            self[key] = value

    def getoverhead(self):
        try:
            return {'overhead': self.overhead, 'cut_coefficients': self.coefficients}
        except:
            if self.distributed:
                print("No overhead found. Please call .circuitsetup().")
            else:
                print("No overhead found. Only available for distributed circuits.")
    
    def remove_global_phase(self,circuit: QuantumCircuit):
        '''
        Remove the global phase from the newest version of ffsim

        parameters
        ----------
        circuit: QuantumCircuit

        returns
        -------
        new_circuit: QuantumCircuit
        
        '''
        dag = circuit_to_dag(circuit)
        dag.remove_all_ops_named("global_phase")
        new_circuit = dag_to_circuit(dag)
        return new_circuit
    
    def circuitsetup(self, verbose=False):
        """
        Set the HF and LUCJ Qiskit circuits up
        
        returns
        -------
        circuit: QuantumCircuit
            Returns the HF+LUCJ Qiskit circuit 
            
        """
    
        # Build molecule
        if verbose:
            print("Building molecule")        
        mol = pyscf.gto.Mole()
        mol.build(
            atom=self.structure,
            basis=self.basisset,
            symmetry=self.sym,
            spin=self.spin_sq,
            charge=self.charge
        )
        # Define active space
        if verbose:
            print("Defining active space")
        n_frozen = self.n_froz
            
        # Get molecular integrals
        if verbose:
            print("Getting molecular orbitals (scf)")
        if self.open_shell:
            scf = pyscf.scf.UHF(mol).run()
        else:
            scf = pyscf.scf.RHF(mol).run()

        if self.num_orbitals is None:
            if self.active_space is None:
                num_orbitals = mol.nao_nr() - n_frozen
            else:
                num_orbitals = len(self.active_space)
        else:
            num_orbitals = self.num_orbitals

        if self.n_electrons is None:
            if self.active_space is None:
                n_electrons = mol.tot_electrons() - 2*n_frozen
            else: 
                active_space = self.active_space
                if self.open_shell:
                    n_electrons = int(sum(scf.mo_occ[0][active_space])) + int(sum(scf.mo_occ[1][active_space]))
                else:
                    n_electrons = int(sum(scf.mo_occ[active_space]))
        else:
            n_electrons = self.n_electrons

        if self.save_molden:
            with open(f"{os.path.basename(self.structure).replace('.xyz','')}.molden", 'w') as f1:
                molden.header(mol, f1)
                molden.orbital_coeff(mol, f1, scf.mo_coeff, ene=scf.mo_energy, occ=scf.mo_occ)

        # Get counts
        num_elec_a = (n_electrons + mol.spin) // 2
        num_elec_b = (n_electrons - mol.spin) // 2

        
        self.num_orbitals = num_orbitals
        self.n_electrons = n_electrons
        self.num_elec_a = num_elec_a
        self.num_elec_b = num_elec_b

        # Get CAS information
        if verbose:
            print("Getting CAS information (from CASCI)")
            # print(f"CAS({num_elec_a+num_elec_b},{num_orbitals})\nalpha={num_elec_a}\nbeta={num_elec_b}")
        cas = pyscf.mcscf.CASCI(scf, num_orbitals, n_electrons)
        # active_space = range(cas.ncore, cas.ncore+cas.ncas)
        
        
        arr = np.mean(scf.mo_energy,axis=0)

        
        
        active_space = self.active_space
        if active_space is None:
            active_space = list(range(cas.ncore,cas.ncore+cas.ncas))
            self.active_space = active_space


        mo = cas.sort_mo(active_space, base=0)
        self.hcore, self.nuclear_repulsion_energy = cas.get_h1cas(mo)
        self.eri = pyscf.ao2mo.restore(1, cas.get_h2cas(mo), num_orbitals)        
        
        
    
    
        # Get CCSD t2 amplitudes for initializing the ansatz
        if verbose:
            print("Getting t2 amplitudes (CCSD)")
        if self.open_shell:
            try:
                ccsd = pyscf.cc.UCCSD(scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]).run()
            except np.linalg.LinAlgError:
                print("DIIS failed, retrying with DIIS disabled.")
                ccsd = pyscf.cc.UCCSD(scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]).set(diis=False).run()            
            # ccsd = pyscf.cc.UCCSD(
            #     scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]
            # ).run()            
        else:
            # ccsd = pyscf.cc.CCSD(
            #     scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]
            # ).run()
            try:
                ccsd = pyscf.cc.CCSD(scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]).run()
            except np.linalg.LinAlgError:
                print("DIIS failed, retrying with DIIS disabled.")
                ccsd = pyscf.cc.CCSD(scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]).set(diis=False).run()
 
        t1 = ccsd.t1
        t2 = ccsd.t2
        
        # Set ffsim parameters
        if verbose:
            print("Setting ffsim parameters")
        n_reps = self.layers 
        alpha_alpha_indices = [(p, p + 1) for p in range(num_orbitals - 1)]
    
        if self.pattern=='heavyhex':
            # Heavy-hex interaction
            alpha_beta_indices = [(p, p) for p in range(0, num_orbitals, 4)]
            
        elif self.pattern=='alltoall':
            # Local operations interation
            alpha_beta_indices = [(p, p) for p in range(0, num_orbitals)]
            
        else:
            # Custom
            alpha_beta_indices = [(p, p) for p in range(0, num_orbitals, self.pattern)]
        
        if verbose:
            print("Running ffsim")
        if self.open_shell:
            beta_beta_indices = [(p, p + 1) for p in range(num_orbitals - 2)]
            ucj_op = ffsim.UCJOpSpinUnbalanced.from_t_amplitudes(
                t2=t2,
                t1=t1,
                n_reps=n_reps,
                interaction_pairs=(alpha_alpha_indices, alpha_beta_indices, beta_beta_indices),
            )
            
        else:
            ucj_op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(
                t2=t2,
                t1=t1,
                n_reps=n_reps,
                interaction_pairs=(alpha_alpha_indices, alpha_beta_indices),
            )

        nelec = (num_elec_a, num_elec_b)
    
        # create an empty quantum circuit
        if verbose:
            print("Creating empty circuit")
        qubits = QuantumRegister(2 * num_orbitals, name="q")
        circuit = QuantumCircuit(qubits)
        
        # prepare Hartree-Fock state as the reference state and append it to the quantum circuit
        if verbose:
            print("Preparing HF reference state")
        circuit.append(ffsim.qiskit.PrepareHartreeFockJW(num_orbitals, nelec), qubits)
        
        # apply the UCJ operator to the reference state
        if verbose:
            print("Applying UCJ operator")
        if self.open_shell:
            circuit.append(ffsim.qiskit.UCJOpSpinUnbalancedJW(ucj_op), qubits)
        else:
            circuit.append(ffsim.qiskit.UCJOpSpinBalancedJW(ucj_op), qubits)
        
        
        

        if self.distributed:
            if verbose:
                print("Cutting circuit")
            # Cut circuit
            subexperiments = self.cutcircuit(circuit)
            self.num_qubits_alpha = subexperiments[0][0].num_qubits
            self.num_qubits_beta = subexperiments[1][0].num_qubits
            self.num_qubits = self.num_qubits_alpha + self.num_qubits_beta
            if verbose:
                print("Circuit setup complete")
            return subexperiments
        self.num_qubits = circuit.num_qubits
        if verbose:
            print("Circuit setup complete")

        
        return circuit

    def heavy_hex_layout(self, cm, norbs):
        '''
        Maps to 127 heavy-hex device automatically given the number of orbitals
    
        parameters
        ----------
        cm: qiskit.transpiler.coupling.CouplingMap
            CouplingMap of the device
        norbs: int
            Number of spatial orbitals
            
        returns
        -------
        spin_a_layout: list
            Qubits for the alpha orbitals
    
        spin_b_layout: list
            Qubits for the beta orbitals
            
        '''
        G=nx.Graph(list(cm.get_edges()))
        alpha_path = []
        beta_path = []
        connectors = []
        # c: connector (coupling term)
        # a: alpha
        # b: beta
        
        for c in np.arange(0, 127, 21):
            if c == 0:
                c = 1
            edges = np.array(list(G.edges(c)))
            if len(edges) >= 2:
                a = edges[0][1]
                b = edges[1][1]
                alpha_path.append(a)
                beta_path.append(b)
                connectors.append(c)
            else:
                print(f"Node {c} has fewer than 2 edges.")
        
        # (starting linker, ending linker)
        alpha_pairs = [(alpha_path[i], alpha_path[i+1]) for i in range(len(alpha_path)-1)]
        beta_pairs = [(beta_path[i], beta_path[i+1]) for i in range(len(beta_path)-1)]
        
        alpha_edge =[nx.shortest_path(G,u,v) for u,v in alpha_pairs]
        beta_edge =[nx.shortest_path(G,u,v) for u,v in beta_pairs]
        
        alpha_path_set = list(set(sum(alpha_edge,[])))
        beta_path_set = list(set(sum(beta_edge,[])))   
        
        # Need to include the number of spatial orbitals
        spin_a_layout, spin_b_layout = alpha_path_set[:norbs], beta_path_set[:norbs]
        return spin_a_layout, spin_b_layout
    
    def find_layout(self, cm, norbs):
       # Generate a graph from the coupling map
        G = nx.Graph(list(cm.get_edges()))
        # Create a copy of the graph to work with
        wG = G.copy()

        # Checkpoints (ancilla qubit positions)
        
        # Find longest diagnonal path. Note that this will be the shortest path
        # between the first and last node
        nodes = list(G.nodes)
        # Finds the longest path on a given canvas
        def longest_path(canvas, start, cutoff):
            available = canvas.copy()
            available.remove_nodes_from(start[:-1])
            
            start_node = start[-1]
            
            target_nodes = list(available.nodes)
            target_nodes.remove(start_node)
            target_nodes = set(target_nodes)
            
            long_path_len = 0
            long_path = None
    
            for path in nx.all_simple_paths(available, 
                                            source=start_node, 
                                            target=target_nodes,
                                            cutoff=cutoff):
                if len(path)>long_path_len:
                    long_path_len = len(path)
                    long_path = path
                
            if long_path is not None:
                print("Path found.")
                long_path = start[:-1] + long_path
                return long_path
            else:
                print("No valid path found.")
                return start
    
        # Finds the optimal mapping of the orbitals to the qubits.
        # Note that thilayouts is recursive
        def find_mapping(canvas, num_qubits, starting_path):
            # print(len(starting_path))
            # print(num_qubits)
            if len(starting_path) >= num_qubits:
                return starting_path
            
            path = longest_path(canvas, starting_path, cutoff=num_qubits)
            
            if len(path) >= num_qubits:
                return path
            
            else:
                if len(starting_path)<4:
                    return False
                
                end_point = len(starting_path) - 4
                starting_path = starting_path[:end_point]
                
                return find_mapping(canvas, num_qubits, starting_path)
    
    
        def find_longest_path(G, cm):
            canvas = [G.subgraph(c).copy() for c in nx.connected_components(G)]
            top_line = []
            nd = 0
            while True:
                if ((nd, nd+1) in list(cm.get_edges())) or ((nd+1, nd) in list(cm.get_edges())):
                    top_line.append(nd)
                    nd+=1
                else:
                    break
            top_line.append(nd)
            top = [max(top_line), min(top_line)]

    
            bottom_line = []
            nd = max(G.nodes)
            while True:
                if ((nd, nd-1) in list(cm.get_edges())) or ((nd-1, nd) in list(cm.get_edges())):
                    bottom_line.append(nd)
                    nd-=1
                else:
                    break
            bottom_line.append(nd)
            bottom = [max(bottom_line), min(bottom_line)]
            
            available = G.copy()
            long_path_len = 0
            long_path = None
            for i, st in enumerate(top):
                print(f"Start: {st}")
                print(f"{i+1} OUT OF {len(top)}")
                for path in nx.all_simple_paths(available, source=st, target=bottom):
                    if len(path)>long_path_len:
                        long_path_len = len(path)
                        long_path = path
            print("Path found")
            return long_path
        
        if not self.distributed:
            # First the default alpha and beta paths may be found immediately
            # from the first and last nodes in the graph
            alpha_default = nx.shortest_path(G, 0, nodes[-3])
            beta_default = nx.shortest_path(G, 2, nodes[-1])
        
            # Finding the diagonal is more convoluted. Any node that is connected
            # both the alpha and beta paths is a checkpoint on the diagonal. Since nodes
            # are index sequentially, taking the average of the alpha and beta paths
            # will contain all midpoints, but also some numericals which are not valid
            # nodes in the graph. These will be culled when checking if there is an edge
            # between the alpha and beta paths at the midpoint.
            midpoints = (np.array(alpha_default) + np.array(beta_default))/2
            checkpoints = []
            
            for a, b, m in zip(alpha_default, beta_default, midpoints):
                if (a, m) and (b, m) in G.edges:
                    checkpoints.append(int(m))
            
            # Old method (hardcoded checkpoints)
            # alpha_cpoints = [x-1 for x in checkpoints]
            # beta_cpoints = [x+1 for x in checkpoints]
            
            # remove the checkpoints two partion the graph into two connected
            # components
            for node in checkpoints:
                wG.remove_node(node)
        
            # Canvas is a list of our two subgraphs (our canvases to paint our
            # layouts on)
            canvas = [wG.subgraph(c).copy() for c in nx.connected_components(wG)]
            alpha_canvas = canvas[0]
            beta_canvas = canvas[1]
            
            # Only taking the first norbitals (we don't need to use an excess)
            alpha_layout = find_mapping(alpha_canvas, norbs, alpha_default)[:norbs]
            beta_layout = find_mapping(beta_canvas, norbs, beta_default)[:norbs]
            
            return alpha_layout, beta_layout
        
        else:
            layout = find_longest_path(G, cm)[:norbs]
            
            return layout, layout
        
    
    
    def cutcircuit(self, circuit, verbose=False):
        # Specify settings for the cut-finding optimizer
        if verbose:
            print("Specifying optimization settings")
        optimization_settings = OptimizationParameters(seed=111)

        # Specify the size of the QPUs available
        if verbose:
            print("Specifying QPU size")
        
        device_constraints = DeviceConstraints(qubits_per_subcircuit=self.num_orbitals)

        # Remove global phase (RGP) from new version of qiskit
        if verbose:
            print("Removing global phase")
        
        CircuitRGP = self.remove_global_phase(circuit.decompose(reps=2))
        
        if verbose:
            print("Finding cuts")
        cut_circuit, metadata = find_cuts(CircuitRGP, optimization_settings, device_constraints)
        
        # observable.paulis needs to be measure_all() aka classical bits, not Paulis... 
        # qc_w_ancilla = cut_wires(cut_circuit)
        observable = SparsePauliOp(['Z'*2*self.num_orbitals])

        # if verbose:
        #     print("Expanding observables")
        # observables_expanded = expand_observables(observable.paulis, cut_circuit, qc_w_ancilla)

        if verbose:
            print("Partitioning")
        # partitioned_problem = partition_problem(
        #     circuit=qc_w_ancilla, observables=observables_expanded
        # )

        partitioned_problem = partition_problem(circuit=cut_circuit,
                                                observables=observable.paulis)        
        subcircuits = partitioned_problem.subcircuits
        subobservables = partitioned_problem.subobservables
        
        if verbose:
            print("Generating cutting experiments")
        subexperiments, coefficients = generate_cutting_experiments(
            circuits=subcircuits, observables=subobservables, num_samples=1_000
        )
        
        overhead = metadata['sampling_overhead']
        self.cuts = metadata['cuts']
        self.lowest_cost = metadata['minimum_reached']
        
        if verbose:
            print(f"Sampling overhead: {overhead}")
            
            for c in subobservables.keys():
                print(f"Subobservables: {subobservables[c]}")
                subcircuits[c].draw('mpl')

        if self.shot_scaling:
            self.shots = int((self.shots*overhead)/len(subcircuits))
        self.coefficients = coefficients
        self.overhead = overhead
        return subexperiments

    def transpile(self, circuit, verbose=False):
        '''
        Transpile circuit to backend

        parameters
        ----------
        circuit: qiskit.circuit.quantumcircuit.QuantumCircuit
            Qiskit quantum circuit

        returns
        -------
        isa_circuit: qiskit.circuit.quantumcircuit.QuantumCircuit
            Qiskit quantum circuit transpiled to backend
        '''
        # Set the device backend
        if verbose:
            print("Setting backend")
        if self.device == 'statevector':
            print('Statevector Backend')
            self.backend_name = 'statevector'
            return circuit    
        
        elif self.device == 'fake':
            print('Fake (ibm_quebec) Backend')
            backend = FakeQuebec()
            backend = AerSimulator.from_backend(backend)
            self.backend_name = 'fake'
            self.backend = backend
            
        else:
            service = QiskitRuntimeService(channel = self.channel, instance=self.instance)
            
            if self.device == 'real' and self.backend_name == 'default':
                #print('Default Backend')
                
                backend = service.least_busy(operational=True, 
                                             simulator=False, 
                                             min_num_qubits=127)
                self.backend = backend
                self.backend_name = backend.name
                
                print(f'Default ({self.backend_name}) Backend')
                
            else:
                service = QiskitRuntimeService(channel = self.channel, instance=self.instance)
                try:
                    backend = service.backend(self.backend_name)
                    self.backend = backend
                    self.backend_name = backend.name
                    
                    print(f'Specific ({self.backend_name}) Backend')
                    
                except Exception as e:
                   print(f'Invalid Backend: {self.backend_name}')
                   return False
        
        # FIX GMJ 4/18/25: Fix this later so that self.num_orbitals < x is this and > x doesn't allow heavy-hex topology
        # spin_a_layout, spin_b_layout = self.heavy_hex_layout(self.backend.coupling_map, self.num_orbitals)
        # TODO: Make sure this substitution works. We also need to make this 
        # general to other circuit topologies, currently, find_layout only works
        # for heavy-hex
        #         
        if verbose:
            print("Transpiling")
        if self.distributed:
            # Transpile
            if verbose:
                print("Generating preset pass managers") 
            a_pass_manager = generate_preset_pass_manager(backend=backend, optimization_level=self.optimization_level, initial_layout=None)
            b_pass_manager = generate_preset_pass_manager(backend=backend, optimization_level=self.optimization_level, initial_layout=None)

            if verbose:
                print("Running qiskit.PRE_INIT")
            a_pass_manager.pre_init = ffsim.qiskit.PRE_INIT
            b_pass_manager.pre_init = ffsim.qiskit.PRE_INIT

            pass_managers = {0:a_pass_manager,1:b_pass_manager}

            if verbose:
                print("Defining subexperiments")
                isa_subexperiments = {}
                def callback_fn():
                    print("Pass complete")
                for label, partition_subexpts in circuit.items():
                    print(f"Running {label} with {len(partition_subexpts)} circuits")
                    isa_subexperiments[label] = pass_managers[label].run(partition_subexpts, callback=callback_fn)
            else:
                
                isa_subexperiments = {label: pass_managers[label].run(partition_subexpts)
                    for label, partition_subexpts in circuit.items()
                }
            # print(f"Gate counts (w/ pre-init passes): {[isa_circuit.count_ops() for isa_circuit in isa_subexperiments.values()]}")
            if verbose:
                print("Returning subexperiments")
            return isa_subexperiments
        
        else:
            if verbose:
                print("Finding layout")
            # spin_a_layout, spin_b_layout = self.find_layout(self.backend.coupling_map, self.num_orbitals)
            # initial_layout = spin_a_layout + spin_b_layout
            
            # GMJ 10/28/25: implement ibm's version
            initial_layout, _ = get_zigzag_physical_layout(self.num_orbitals, backend=self.backend)
            # Transpile
            pass_manager = generate_preset_pass_manager(backend=self.backend, 
                                                        optimization_level=self.optimization_level,
                                                        initial_layout=initial_layout)
            # with PRE_INIT passes
            # We will use the circuit generated by this pass manager for hardware execution
            pass_manager.pre_init = ffsim.qiskit.PRE_INIT
            isa_circuit = pass_manager.run(circuit)
            # print(f"Gate counts (w/ pre-init passes): {isa_circuit.count_ops()}")
            if verbose:
                print("Returning subexperiments")
                from qiskit.visualization import plot_coupling_map, plot_circuit_layout
                 
                
                plot_circuit_layout(isa_circuit, backend,'physical')
                plt.tight_layout()
                plt.savefig("test_couplingmap.png",dpi=300,bbox_inches='tight')
                plt.show()                
            return isa_circuit

    def run_device(self, circuit):
        if self.distributed:
            if self.device == 'statevector':
                sampler = StatevectorSampler(default_shots=self.shots, seed=42)
                jobs = {
                    label: sampler.run(subsystem_subexpts, shots=self.shots)
                    for label, subsystem_subexpts in circuit.items()
                }

            else:
                
                with Batch(backend=self.backend) as batch:
                    sampler = Sampler(mode=batch)
                    jobs = {
                        label: sampler.run(subsystem_subexpts, shots=self.shots)
                        for label, subsystem_subexpts in circuit.items()
                    }
            return jobs
        else:
            if self.device == 'statevector':
                # Initialize ffsim Sampler
                # Statevector
                sampler = ffsim.qiskit.FfsimSampler(default_shots=self.shots, seed=42)
                # Form PUB, submit job, retrieve job result, and extract first (and only) PUB result
                job = sampler.run([circuit])
                
            else:
                sampler = Sampler(mode=self.backend)
                job = sampler.run([circuit],shots=self.shots)#,shots=200_000)
            return job

    def getresults(self, jobs):
        if self.distributed:
            # Retrieve results
            results = {label: job.result() for label, job in jobs.items()}

            a_res = results[0]
            b_res = results[1]
        
            counts = []
            for a,b in zip(a_res,b_res):
                a_count = a.data['observable_measurements'].get_counts()
                b_count = b.data['observable_measurements'].get_counts()

                ab_count = {bk+ak:(av+bv)//2 for (ak,av),(bk,bv) in zip(a_count.items(),b_count.items())}
                counts.append(ab_count)
        else:
            primitive_result = jobs.result()
            pub_result = primitive_result[0]
            counts = pub_result.data.meas.get_counts()
        return counts
    
    def _batch_helper(self, batches, max_davidson_cycles, j):
        energy_sci, coeffs_sci, avg_occs, spin = solve_fermion(
            batches[j],
            self.hcore,
            self.eri,
            open_shell=self.open_shell,
            spin_sq=self.spin_sq,
            max_davidson=max_davidson_cycles,
        )
        energy_sci += self.nuclear_repulsion_energy

        return energy_sci, spin, avg_occs, coeffs_sci

    def postprocess(self, counts, iterations, n_batches, samples_per_batch, max_davidson_cycles, num_jobs=1):
        if self.distributed:
            bit_prob_full = []
            for i in counts:
                bit_prob_full.append(counts_to_arrays(i))
            bitstring_matrix_full, probs_arr_full = bit_prob_full[0]
        else:
            bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts)

        rng = np.random.default_rng(12345)
        jax.config.update("jax_enable_x64", True)

        # tell JAX we are using CPU
        jax.config.update('jax_platform_name', 'gpu')
        # configure jax to use 64 bit mode        
        # SQD options
        energy_tol = 1e-3
        occupancies_tol = 1e-3

        # Eigenstate solver options
        # TODO: Double check this
        symmetrize_spin = not self.open_shell
        carryover_threshold = 1e-4

        # Pass options to the built-in eigensolver. If you just want to use the defaults,
        # you can omit this step, in which case you would not specify the sci_solver argument
        # in the call to diagonalize_fermionic_hamiltonian below.
        # TODO: Make sure mpi_opts are fine
        sci_solver = partial(solve_sci_batch, spin_sq=0.0)

        # List to capture intermediate results
        result_history = []

        def callback(results: list[SCIResult]):
            result_history.append(results)
            iteration = len(result_history)
            print(f"Iteration {iteration}")
            for i, result in enumerate(results):
                print(f"\tSubsample {i}")
                print(f"\t\tEnergy: {result.energy + self.nuclear_repulsion_energy}")
                print(
                    f"\t\tSubspace dimension: {np.prod(result.sci_state.amplitudes.shape)}"
                )

        bit_array = BitArray.from_bool_array(bitstring_matrix_full)

        result = diagonalize_fermionic_hamiltonian(
            self.hcore,
            self.eri,
            bit_array,
            samples_per_batch=samples_per_batch,
            norb=self.num_orbitals,
            nelec=(self.num_elec_a, self.num_elec_b), 
            num_batches=n_batches,
            energy_tol=energy_tol,
            occupancies_tol=occupancies_tol,
            max_iterations=iterations,
            sci_solver=sci_solver,
            symmetrize_spin=symmetrize_spin,
            carryover_threshold=carryover_threshold,
            callback=callback,
            seed=12345,
        )

        return counts, result

    def setupjob(self, circuit=None):
        if circuit is None:
            circuit = self.circuitsetup()
        if not self.distributed:
            circuit.measure_all()
        isa_circuit = self.transpile(circuit)
        job = self.run_device(isa_circuit)
        return job

    def __call__(self, iterations, n_batches, samples_per_batch, max_davidson_cycles, num_jobs=1):
        # W/o LO use .measure_all()
        job = self.setupjob()
        counts = self.getresults(job)

        # Convert counts into bitstring and probability arrays
        return self.postprocess(counts, iterations, n_batches, samples_per_batch, max_davidson_cycles, num_jobs)
