import os
import datetime
import subprocess
import importlib.metadata
import numpy as np
import pyscf
import pyscf.cc
import pyscf.mcscf
from pyscf.tools import molden
import ffsim
import json
from functools import partial

from qiskit import QuantumCircuit, QuantumRegister, qpy, transpile
from qiskit.primitives import BitArray
from qiskit.converters import circuit_to_dag, dag_to_circuit
from qiskit.quantum_info import SparsePauliOp
from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit.visualization import plot_circuit_layout

from qiskit_aer import AerSimulator
from qiskit_aer.primitives import SamplerV2 as AerSampler

from qiskit_addon_sqd.counts import bit_array_to_arrays
from qiskit_addon_sqd.fermion import SCIResult, diagonalize_fermionic_hamiltonian

from qiskit_ibm_runtime.fake_provider import FakeQuebec
from qiskit_ibm_runtime import QiskitRuntimeService, Batch
from qiskit_ibm_runtime import SamplerV2 as Sampler

from qiskit_addon_cutting import partition_problem, generate_cutting_experiments
from qiskit_addon_cutting.automated_cut_finding import find_cuts,OptimizationParameters,DeviceConstraints
from qiskit_addon_cutting.qpd import TwoQubitQPDGate



from .ibm_layout_finder import get_zigzag_physical_layout, get_linear_physical_layout


# Classical registers that qiskit-addon-cutting (>= 0.5) puts on every subexperiment.
OBS_REGISTER = "observable_measurements"
QPD_REGISTER = "qpd_measurements"

# How negative recombined weights are turned into SQD sampling weights (PostprocessFulqrum).
NEGATIVE_WEIGHT_MODES = ("clip", "nearest", "abs")


def _register_bits(data, name):
    """BitArray of classical register `name` from a SamplerV2 DataBin, or None if absent."""
    return data[name] if name in data.keys() else None


def qpd_parity_sign(qpd_bits, num_shots):
    """Per-shot QPD sign (-1)**parity(qpd bits), as qiskit-addon-cutting's
    reconstruct_expectation_values applies it (its `qpd_factor`). +1 for every shot of a
    subexperiment that has no QPD measurements."""
    if qpd_bits is None or qpd_bits.num_bits == 0:
        return np.ones(num_shots, dtype=np.int64)
    parity = qpd_bits.to_bool_array().sum(axis=-1) % 2
    return 1 - 2 * parity.astype(np.int64)


def _accumulate_rows(rows, weights):
    """Sum `weights` over identical rows of a packed (n_shots, n_bytes) uint8 array."""
    rows = np.ascontiguousarray(rows)
    view = rows.view(np.dtype((np.void, rows.shape[1]))).ravel()
    uniq, inv = np.unique(view, return_inverse=True)
    summed = np.bincount(inv.ravel(), weights=weights, minlength=len(uniq))
    return uniq.view(np.uint8).reshape(len(uniq), rows.shape[1]), summed


def recombine_qpd_subexperiments(alpha_results, beta_results, coefficients, signed=True):
    """Recombine gate-cut alpha/beta subexperiment results into one weighted bitstring set for SQD.

    Shot j of the alpha subexperiment i is joined with shot j of the beta subexperiment i
    (per-shot concatenation, see combine_subsystem_counts). The joined string gets the weight

        w = c_i * (-1)**(parity(alpha qpd bits) + parity(beta qpd bits))

    which is the per-shot weight qiskit-addon-cutting uses in reconstruct_expectation_values
    (c_i is the signed QPD coefficient, the parity factor is its `qpd_factor`). Because every
    projector |x><x| is a sum of Z strings, the same weight gives an unbiased quasi-probability
    estimate of the uncut circuit's distribution. Weights are summed over identical strings and
    normalised to sum 1, so individual entries can be negative.

    signed=False drops the parity factor. That is the recombination RunDevice used before
    2026-12-01 (equivalent to the circuit with the cut gates deleted, see the 11-27 exact tests);
    it is kept only so old counts files can be reproduced.

    Returns (bitstring_matrix, weights): a bool matrix in the counts_to_arrays layout (leftmost
    character first, beta|alpha with alpha on the right as in ffsim) and the normalised weights.
    """
    if not (len(alpha_results) == len(beta_results) == len(coefficients)):
        raise ValueError(f"{len(alpha_results)} alpha, {len(beta_results)} beta results "
                         f"and {len(coefficients)} coefficients")
    all_rows, all_w = [], []
    num_bits = None
    for i, c in enumerate(coefficients):
        a, b = alpha_results[i].data, beta_results[i].data
        joined = BitArray.concatenate_bits([a[OBS_REGISTER], b[OBS_REGISTER]])
        shots = joined.num_shots
        if num_bits is None:
            num_bits = joined.num_bits
        if signed:
            sign = (qpd_parity_sign(_register_bits(a, QPD_REGISTER), shots)
                    * qpd_parity_sign(_register_bits(b, QPD_REGISTER), shots))
        else:
            sign = np.ones(shots, dtype=np.int64)
        rows, w = _accumulate_rows(joined.array.reshape(shots, -1), float(c) * sign)
        all_rows.append(rows)
        all_w.append(w)
    uniq, weights = _accumulate_rows(np.concatenate(all_rows), np.concatenate(all_w))
    total = weights.sum()
    if not total > 0:
        raise ValueError(f"recombined weights sum to {total}; cannot normalise")
    bitstring_matrix = np.unpackbits(uniq, axis=1)[:, -num_bits:].astype(bool)
    return bitstring_matrix, weights / total


def signed_subexperiment_counts(alpha_data, beta_data):
    """Signed counts of ONE subexperiment: {beta|alpha string: sum over its shots of
    (-1)**(parity(alpha qpd bits) + parity(beta qpd bits))}. Multiplying by the subexperiment's
    coefficient c_i and summing over subexperiments gives the same weights as
    recombine_qpd_subexperiments. For code that keeps per-subexperiment count dicts."""
    joined = BitArray.concatenate_bits([alpha_data[OBS_REGISTER], beta_data[OBS_REGISTER]])
    shots = joined.num_shots
    sign = (qpd_parity_sign(_register_bits(alpha_data, QPD_REGISTER), shots)
            * qpd_parity_sign(_register_bits(beta_data, QPD_REGISTER), shots))
    out = {}
    for s, sg in zip(joined.get_bitstrings(), sign):
        out[s] = out.get(s, 0) + int(sg)
    return out


def quasi_to_probabilities(weights, mode="clip"):
    """Turn recombined QPD weights (may be negative) into a probability vector for SQD sampling.

    mode
      'clip'    : set negative weights to zero and renormalise (the behaviour before 2026-12-01).
      'nearest' : closest probability vector in the 2-norm (Smolin, Gambetta & Smith,
                  PRL 108, 070502 (2012); the same algorithm as qiskit's
                  QuasiDistribution.nearest_probability_distribution). It zeroes the most negative
                  entries and subtracts their total mass evenly from the rest, so the ordering of
                  the survivors is unchanged and some small positive entries are also zeroed.
      'abs'     : |w| / sum |w|. Keeps every measured string, weighted by magnitude.
    """
    w = np.asarray(weights, dtype=float)
    if mode == "clip":
        p = np.clip(w, 0, None)
    elif mode == "abs":
        p = np.abs(w)
    elif mode == "nearest":
        q = w / w.sum()
        order = np.argsort(q, kind="stable")
        qs = q[order]
        n = len(qs)
        # beta_k = total mass of the k smallest entries; entry k survives once
        # qs[k] + beta_k / (n - k) >= 0 (and so does every larger entry).
        beta = np.concatenate(([0.0], np.cumsum(qs)[:-1]))
        keep = qs + beta / (n - np.arange(n)) >= 0
        k = int(np.argmax(keep)) if keep.any() else n
        ps = np.zeros(n)
        if k < n:
            ps[k:] = qs[k:] + beta[k] / (n - k)
        p = np.empty(n)
        p[order] = ps
    else:
        raise ValueError(f"negative_weights must be one of {NEGATIVE_WEIGHT_MODES}, got {mode!r}")
    return p / p.sum()


def _package_versions():
    names = ["qiskit", "qiskit-addon-cutting", "qiskit-addon-sqd", "qiskit-ibm-runtime",
             "qiskit-aer", "ffsim", "pyscf", "numpy"]
    out = {}
    for n in names:
        try:
            out[n] = importlib.metadata.version(n)
        except importlib.metadata.PackageNotFoundError:
            out[n] = None
    return out


def _repo_commit():
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=os.path.dirname(os.path.abspath(__file__)),
                              capture_output=True, text=True, timeout=10).stdout.strip() or None
    except Exception:
        return None


def _job_info(job):
    info = {"job_id": None, "creation_date": None}
    try:
        info["job_id"] = job.job_id()
    except Exception:
        pass
    try:
        cd = job.creation_date
        info["creation_date"] = cd.isoformat() if hasattr(cd, "isoformat") else (str(cd) if cd else None)
    except Exception:
        pass
    return info


def combine_subsystem_counts(alpha_bits, beta_bits):
    """Correctly recombine one subexperiment's alpha/beta subsystem BitArrays into joint counts.

    NOTE (2026-12-01): these are unweighted counts of the observable register only. They carry
    neither the QPD coefficient nor the per-shot QPD sign; RunDevice now uses
    recombine_qpd_subexperiments for that.

    alpha_bits and beta_bits come from two INDEPENDENT circuit executions (the cut severs the
    circuit, so there is no shot-by-shot correlation between them) with the same number of shots.
    The only valid way to pair them into joint "beta+alpha" bitstrings is by shot index -- i.e.
    per-shot concatenation, which is exactly what qiskit's BitArray.concatenate_bits does (its own
    docstring: "equivalent to per-shot bitstring concatenation").

    This replaces the previous `{bk+ak: (av+bv)//2 for (ak,av),(bk,bv) in
    zip(a_count.items(), b_count.items())}` pattern, which called .get_counts() first (collapsing
    away per-shot order, leaving only a dict keyed by distinct bitstring in insertion order) and
    then zipped the two dicts positionally -- pairing dict entries that have no correspondence to
    each other, and silently truncating to min(len(a_count), len(b_count)), dropping any bitstrings
    beyond that length. Averaging two independent marginal counts as if they were one joint count
    has no statistical basis either way; per-shot concatenation is what the sampling-based
    reconstruction actually calls for.
    """
    combined = BitArray.concatenate_bits([alpha_bits, beta_bits])
    return combined.get_counts()


class LUCJ:
    def __init__(self, 
                 structure, 
                 basisset,
                 sym, 
                 n_froz = 0, 
                 active_space=None, 
                 n_electrons = None, 
                 n_orbitals=None, 
                 spin_sq = 0, 
                 charge=0, 
                 pattern = 'heavyhex', 
                 layers = 1, 
                 save_molden = False, 
                 device = 'statevector',
                 shots = 10_000, 
                 optimization_level = 3, 
                 token = None,
                 channel='ibm_quantum',
                 instance='ibm-q/open/main',
                 # basis_gates = 'real', # GMJ 11/14/25: removed as it's not implemented
                 distributed=False, 
                 backend_name='default',
                 energy_tol = 1e-08,
                 occupancies_tol = 1e-05,
                 max_iterations = 100,
                 num_batches = 1,
                 samples_per_batch = 300,
                 carryover_threshold = 1e-4,
                 max_cycle = 200,
                 temp_dir="./",
                 clean_temp_dir=False,
                 n_jobs=None,
                 savecircuits=True,
                 enable_measure_twirling=False,
                 transpile_num_processes=None,
                 negative_weights='clip',
                 sqd_seed=12345,
                 verbose=False):
                 # shot_scaling=True
                 # fractional_gates=False):# GMJ 11/14/25:removed as it's not implemented
        
        """
        Initialize PySCF, ffsim, and Qiskit parameters
        
        Parameters
        ----------
        structure: str/list/array
            If type(structure)==str, this should be a path, but if it is a list or an array make it the xyz coords.
            
        basisset: str
            Basis set
            
        sym: str
            Molecular point group
        
        n_froz: int
            Number of frozen orbitals
        
        active_space: list (default = None)
            Index of MOs in the active space. Default is the number of frozen orbitals to the total number of MOs
        
        n_electrons: int (default = None)
            Number of electrons in the active space
            
        n_orbitals: int (default = None)
            Number of spatial orbitals in the active space
                        
        spin_sq: int (default = 0)
            Number of unpaired electrons 2S, default 2S=0, i.e. S=0
        
        charge: int (default = 0)
            Charge of the molecular system
            
        pattern: str/int (default = 'heavyhex')
            Pattern of the qubit layout. 
            Options: 'heavyhex', 'alltoall', custom integer referring to the number of interaction terms
        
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
        
        token:  str (default = None)
            API token
        
        channel: str (default = 'ibm_quantum')
            Channel for qiskit-runtime
        
        instance: str (default = 'ibm-q/open/main')
        
        distributed: bool (default = False)
            Use distributed LUCJ
        
        energy_tol: float (default = 1e-08)
            Tolerance for the recovered energy 
        
        occupancies_tol: float (default = 1e-05)
            Tolerance for the occupation numbers
        
        max_iterations: int (default = 100)
            Number of SQD iterations
        
        num_batches: int (default = 1)
            Number of SQD batches
        
        samples_per_batch: int (default = 300)
            Number of samples in SQD batch
        
        carryover_threshold: float (default = 1e-4)
        
        max_cycle: int (default = 200)
            Related to the Davidson algorithm cycles
        
        temp_dir: str (default = "./")
            Dice plugin parameter
        
        clean_temp_dir: bool (default = False)
            Dice plugin parameter
        
        n_jobs: int (default = None)    
            Dice plugin parameter. This is used in `mpirun -np n_jobs`

        savecircuits: bool (default = True)
            Save the ISA circuits to a qpy file and a png of the circuit on the physical hardware

        enable_measure_twirling: bool (default = False)
            Error mitigation: sets `sampler.options.twirling.enable_measure = True` on the
            qiskit-ibm-runtime SamplerV2 used for real/fake device runs. No effect on the
            statevector device (StatevectorSampler/FfsimSampler have no twirling option).

        transpile_num_processes: int (default = None)
            Number of worker processes Qiskit uses when transpiling the list of cut
            subexperiments (`PassManager.run(..., num_processes=...)`). None uses Qiskit's
            default (one per physical core). Each worker holds a full copy of a large circuit,
            so lower this for large active spaces to avoid running out of memory.

        sqd_seed: int or None (default = 12345)
            Seed of the SQD random draws (configuration recovery and batch sampling) on both the
            Fulqrum and the PySCF/Dice paths. None reproduces the old unseeded Fulqrum runs.

        negative_weights: str (default = 'clip')
            dLUCJ only, Fulqrum path. How the negative entries of the recombined QPD
            quasi-probability are handled before SQD sampling: 'clip' (zero and renormalise,
            the original behaviour), 'nearest' (closest probability vector, Smolin et al. 2012)
            or 'abs' (|w| renormalised). See quasi_to_probabilities().

        verbose: bool (default = False)
            Printing option
        """
                 

        # PySCF arguments
        self.structure=structure
        self.basisset=basisset
        self.sym=sym
        self.n_froz=n_froz
        self.active_space = active_space
        self.n_electrons=n_electrons
        self.num_orbitals=n_orbitals
        self.spin_sq=spin_sq
        self.charge=charge
        self.save_molden=save_molden
          
        if self.spin_sq==0:
            self.open_shell=False
        else:
            self.open_shell=True

        self.name = os.path.basename(self.structure).replace(".xyz","")
        
        # ffsim arguments
        self.pattern=pattern
        self.layers=layers

        # qiskit arguments
        self.device=device
        self.shots=shots
        self.original_shots = shots
        self.optimization_level=optimization_level
        self.token = token 
        self.channel=channel
        self.instance=instance
        self.distributed=distributed

        # Print options
        self.savecircuits = savecircuits
        self.verbose = verbose

        # Error mitigation
        self.enable_measure_twirling = enable_measure_twirling
        self.transpile_num_processes = transpile_num_processes

        if negative_weights not in NEGATIVE_WEIGHT_MODES:
            raise ValueError(f"negative_weights must be one of {NEGATIVE_WEIGHT_MODES}, got {negative_weights!r}")
        self.negative_weights = negative_weights
        self.sqd_seed = sqd_seed
        # Number of QPD samples drawn by generate_cutting_experiments. Finite (1,000) for hardware
        # runs; exact (noiseless, all-terms) tests need np.inf.
        self.qpd_num_samples = 1_000
        

            
        self.backend_name = backend_name
        self.backend = backend_name
        if self.distributed:
            self.shot_scaling = True
            self.general_name = f"{self.shots}_{self.name}_{self.basisset}_L{self.layers}_{self.device}_{self.backend_name}_dLUCJ"
        else:
            self.shot_scaling = False
            self.general_name = f"{self.shots}_{self.name}_{self.basisset}_L{self.layers}_{self.device}_{self.backend_name}_LUCJ"
            
        # SQD and configuration recovery
        self.energy_tol = energy_tol
        self.occupancies_tol = occupancies_tol
        self.max_iterations = max_iterations
        self.num_batches = num_batches
        self.samples_per_batch = samples_per_batch
        self.carryover_threshold = carryover_threshold
        self.max_cycle = max_cycle

        # Dice plugin options
        self.temp_dir=temp_dir
        self.clean_temp_dir=clean_temp_dir
        self.n_jobs=n_jobs

        
    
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
    
    def Initialize(self):
        """
        Initialize electronic structure data
        
        """
    
        # Build molecule
        if self.verbose:
            print("Building molecule")        
        mol = pyscf.gto.Mole()
        mol.build(
            atom=self.structure,
            basis=self.basisset,
            symmetry=self.sym,
            spin=self.spin_sq,
            charge=self.charge
        )
        if self.verbose:
            mol.verbose = 4
        else:
            mol.verbose = 0
        
        # Run Hartree-Fock
        if self.verbose:
            print("Running Hartree-Fock")
            
        if self.open_shell:
            scf = pyscf.scf.UHF(mol).run()
        else:
            n_active = len(self.active_space) if self.active_space is not None else mol.nao_nr() - self.n_froz
            if np.sum(mol.nelec)<=30 and n_active<=30:
                scf = pyscf.scf.RHF(mol).run()
            else:
                # Increase cycles and remove linear dependence
                mol.max_cycle = 500
                scf = pyscf.scf.RHF(mol).apply(pyscf.scf.addons.remove_linear_dep_).run()            

                
        if self.verbose:
            print("Sanity check")
            print(f"Number of frozen: {self.n_froz}")
            print(f"Active space: {self.active_space}")
            print(f"Number of active electrons: {self.n_electrons}")
            print(f"Number of active orbitals: {self.num_orbitals}")
            
        
        # Number of frozen orbitals
        n_frozen = self.n_froz    
         
        # Determine number of orbitals
        if self.num_orbitals is not None:
            num_orbitals = self.num_orbitals
        elif self.active_space is not None:
            num_orbitals = len(self.active_space)
        else:
            num_orbitals = mol.nao_nr() - n_frozen
        
        # Determine number of electrons
        if self.n_electrons is not None:
            n_electrons = self.n_electrons
        elif self.active_space is not None:
            active_space = self.active_space
            mo_occ = scf.mo_occ
            if self.open_shell:
                n_electrons = int(sum(mo_occ[0][active_space]) + sum(mo_occ[1][active_space]))
            else:
                n_electrons = int(sum(mo_occ[active_space]))
        else:
            n_electrons = mol.tot_electrons() - 2 * n_frozen
        
        # Save the orbitals to file
        if self.verbose:
            print("Saving orbitals to a molden file")
        if self.save_molden:
            # with open(f"{self.general_name}.molden", 'w') as f1:
                # molden.header(mol, f1)
                # molden.orbital_coeff(mol, f1, scf.mo_coeff, ene=scf.mo_energy, occ=scf.mo_occ)
            molden.from_mo(mol, f"{self.general_name}.molden", scf.mo_coeff,ene=scf.mo_energy, occ=scf.mo_occ)
            # molden.dump_scf(scf,f"{self.general_name}.molden")

        # Determine the number of alpha and beta electrons
        num_elec_a = (n_electrons + mol.spin) // 2
        num_elec_b = (n_electrons - mol.spin) // 2

        self.num_orbitals = num_orbitals
        self.n_electrons = n_electrons
        self.num_elec_a = num_elec_a
        self.num_elec_b = num_elec_b

        # Get CAS information
        if self.verbose:
            print("Getting CAS information (from CASCI)")
            print(f"CAS({num_elec_a+num_elec_b},{num_orbitals})\nalpha={num_elec_a}\nbeta={num_elec_b}")

        # Use CASCI code to create the one- and two-electron integrals
        # We also grab the nuclear repulsion energy here
        cas = pyscf.mcscf.CASCI(scf, num_orbitals, n_electrons)
        
        if self.active_space is None:
            active_space = list(range(cas.ncore,cas.ncore+cas.ncas))
            self.active_space = active_space
        else:
            active_space = self.active_space
            
        if self.fcidump_file is None:
            mo = cas.sort_mo(active_space, base=0)
            self.hcore, self.nuclear_repulsion_energy = cas.get_h1cas(mo)
            self.eri = pyscf.ao2mo.restore(1, cas.get_h2cas(mo), num_orbitals)        
            if self.verbose:
                print("Dumping FCIDUMP in this directory, be careful!")    
            
            pyscf.tools.fcidump.from_mcscf(cas, self.general_name+"_FCIDUMP")
            
        elif os.path.exists(self.fcidump_file):
            cas = pyscf.tools.fcidump.to_scf(self.fcidump_file)
            self.hcore = cas.get_hcore()
            self.eri = pyscf.ao2mo.restore(1, cas._eri, num_orbitals)
            self.nuclear_repulsion_energy = cas.mol.energy_nuc()
        else:
            raise FileNotFoundError(f"fcidump_file not found: {self.fcidump_file}")
            
        
        # Get CCSD t2 amplitudes for initializing the ansatz. Only Circuit() (called from
        # RunDevice()) consumes t1/t2, and RunDevice() only runs when self.runjobs is True and
        # bitarraypath is None -- a postprocess-only call (runjobs=False, bitarraypath=counts)
        # never touches them, so skip the CCSD solve entirely in that case. For large active
        # spaces this was the dominant cost of a postprocess-only run (hours, vs. the SQD
        # diagonalization itself).
        if self.runjobs and self.bitarraypath is None:
            if self.verbose:
                print("Getting t2 amplitudes (CCSD)")
            if self.open_shell:
                try:
                    ccsd = pyscf.cc.UCCSD(scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]).run()
                except np.linalg.LinAlgError:
                    print("DIIS failed, retrying with DIIS disabled.")
                    ccsd = pyscf.cc.UCCSD(scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]).set(diis=False).run()
            else:
                try:
                    ccsd = pyscf.cc.CCSD(scf, frozen=[i for i in range(scf.mo_coeff.shape[1]) if i not in active_space]).run()
                    # ccsd = pyscf.cc.CCSD(scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]).run()
                except np.linalg.LinAlgError:
                    print("DIIS failed, retrying with DIIS disabled.")
                    ccsd = pyscf.cc.CCSD(scf, frozen=[i for i in range(scf.mo_coeff.shape[1]) if i not in active_space]).set(diis=False).run()
                    # ccsd = pyscf.cc.CCSD(scf, frozen=[i for i in range(mol.nao_nr()) if i not in active_space]).set(diis=False).run()


            # P.S. for reproducibility you can easily regenerate the amplitudes using the FCIDUMP data...
            self.t1 = ccsd.t1
            self.t2 = ccsd.t2
        else:
            self.t1 = None
            self.t2 = None

    def Circuit(self):        
        """
        returns
        -------
        circuit: QuantumCircuit
            Returns the HF+LUCJ Qiskit circuit 
        """        
        # Set ffsim parameters
        if self.verbose:
            print("Setting ffsim parameters")
            
        n_reps = self.layers 
        alpha_alpha_indices = [(p, p + 1) for p in range(self.num_orbitals - 1)]
    
        if self.pattern=='heavyhex':
            # Heavy-hex interaction
            alpha_beta_indices = [(p, p) for p in range(0, self.num_orbitals, 4)]
            
        elif self.pattern=='alltoall':
            # Local operations interation
            alpha_beta_indices = [(p, p) for p in range(0, self.num_orbitals)]
            
        else:
            # Custom
            alpha_beta_indices = [(p, p) for p in range(0, self.num_orbitals, self.pattern)]
        
        if self.verbose:
            print("Running ffsim")
        if self.open_shell:
            # Same nearest-neighbour pairs as alpha-alpha. This was range(norb - 2) until 2026-12-01,
            # which dropped the last beta-beta pair from every open-shell circuit run so far.
            beta_beta_indices = [(p, p + 1) for p in range(self.num_orbitals - 1)]
            ucj_op = ffsim.UCJOpSpinUnbalanced.from_t_amplitudes(
                t2=self.t2,
                t1=self.t1,
                n_reps=n_reps,
                interaction_pairs=(alpha_alpha_indices, alpha_beta_indices, beta_beta_indices),
            )
            
        else:
            ucj_op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(
                t2=self.t2,
                t1=self.t1,
                n_reps=n_reps,
                interaction_pairs=(alpha_alpha_indices, alpha_beta_indices),
            )
            
        # create an empty quantum circuit
        if self.verbose:
            print("Creating empty circuit")
        qubits = QuantumRegister(2 * self.num_orbitals, name="q")
        circuit = QuantumCircuit(qubits)
        
        # prepare Hartree-Fock state as the reference state and append it to the quantum circuit
        if self.verbose:
            print("Preparing HF reference state")
        nelec = (self.num_elec_a, self.num_elec_b)            
        circuit.append(ffsim.qiskit.PrepareHartreeFockJW(self.num_orbitals, nelec), qubits)
        
        # apply the UCJ operator to the reference state
        if self.verbose:
            print("Applying UCJ operator")
        if self.open_shell:
            circuit.append(ffsim.qiskit.UCJOpSpinUnbalancedJW(ucj_op), qubits)
        else:
            circuit.append(ffsim.qiskit.UCJOpSpinBalancedJW(ucj_op), qubits)
        
        if self.distributed:
            if self.verbose:
                print("Cutting circuit")
            # Cut circuit
            subexperiments = self.cutcircuit(circuit)
            self.num_qubits_alpha = subexperiments[0][0].num_qubits
            self.num_qubits_beta = subexperiments[1][0].num_qubits
            self.num_qubits = self.num_qubits_alpha + self.num_qubits_beta
            if self.verbose:
                print("Circuit setup complete")
            return subexperiments
        
        circuit.measure_all()            
        self.num_qubits = circuit.num_qubits
        if self.verbose:
            print("Circuit setup complete")

        
        return circuit

    def _combine_dicts(self, dict1, dict2):
        result = {}
        dict1keys = dict1.keys()
        dict2keys = dict2.keys()
        
        for key in dict1keys:
            result[key] = dict1[key]
            if key in dict2keys:
                result[key] += dict2[key]
        
        for key in dict2keys:
            if key not in dict1keys:
                result[key] = dict2[key]
        
        return result
    
    def _check_alpha_beta_partition(self, cut_circuit):
        """RunDevice joins the two halves as beta|alpha, which is only right if find_cuts split the
        circuit into exactly the alpha qubits 0..norb-1 (partition label 0, since
        qiskit-addon-cutting orders partitions by lowest qubit index) and the beta qubits
        norb..2norb-1, with gate cuts only (no wire cuts adding qubits)."""
        n = self.num_orbitals
        if cut_circuit.num_qubits != 2 * n:
            raise RuntimeError(f"cut circuit has {cut_circuit.num_qubits} qubits, expected {2*n} (wire cut?)")
        parent = list(range(cut_circuit.num_qubits))
        def find(q):
            while parent[q] != q:
                parent[q] = parent[parent[q]]
                q = parent[q]
            return q
        for instr in cut_circuit.data:
            if isinstance(instr.operation, TwoQubitQPDGate):
                continue
            qs = [cut_circuit.find_bit(q).index for q in instr.qubits]
            for q in qs[1:]:
                parent[find(q)] = find(qs[0])
        groups = {}
        for q in range(cut_circuit.num_qubits):
            groups.setdefault(find(q), set()).add(q)
        parts = sorted((sorted(g) for g in groups.values()), key=min)
        if parts != [list(range(n)), list(range(n, 2 * n))]:
            raise RuntimeError(f"find_cuts did not split the circuit into alpha|beta halves: {parts}")

    def cutcircuit(self, circuit):
        # Specify settings for the cut-finding optimizer
        if self.verbose:
            print("Specifying optimization settings")
        optimization_settings = OptimizationParameters(seed=111)

        # Specify the size of the QPUs available
        if self.verbose:
            print("Specifying QPU size")
        
        device_constraints = DeviceConstraints(qubits_per_subcircuit=self.num_orbitals)

        # Remove global phase (RGP) from new version of qiskit
        if self.verbose:
            print("Removing global phase")
        
        CircuitRGP = self.remove_global_phase(circuit.decompose(reps=2))
        
        if self.verbose:
            print("Finding cuts")
        cut_circuit, metadata = find_cuts(CircuitRGP, optimization_settings, device_constraints)
        
        # observable.paulis needs to be measure_all() aka classical bits, not Paulis... 
        observable = SparsePauliOp(['Z'*2*self.num_orbitals])


        if self.verbose:
            print("Partitioning")
            
        self._check_alpha_beta_partition(cut_circuit)
        partitioned_problem = partition_problem(circuit=cut_circuit,
                                                observables=observable.paulis)        
        subcircuits = partitioned_problem.subcircuits
        subobservables = partitioned_problem.subobservables
        
        if self.verbose:
            print("Generating cutting experiments")
        subexperiments, coefficients = generate_cutting_experiments(
            circuits=subcircuits, observables=subobservables, num_samples=self.qpd_num_samples
        )

        # Save these all to file somehow
        self.cuts = metadata['cuts']
        self.lowest_cost = metadata['minimum_reached']
        # generate_cutting_experiments returns (weight, WeightType) pairs. Keep the signed weight
        # as a float (what RunDevice and _meta.json use) and the type for the run metadata.
        self.coefficients = [float(c[0]) for c in coefficients]
        self.coefficient_types = [getattr(c[1], 'name', str(c[1])) for c in coefficients]
        self.overhead = metadata['sampling_overhead']
        #GMJ 5/13/26: add number of subcircuits len(subcircuits) + self.shots original number shots
        
        
        
        if self.verbose:
            print(f"Sampling overhead: {self.overhead}")
            for c in subobservables.keys():
                print(f"Subobservables: {subobservables[c]}")
                subcircuits[c].draw('mpl')
    
        if self.shot_scaling:
            # GMJ 8/24/25 Replaced len(subcircuits) with len(coefficients)
            self.shots = int((self.original_shots*self.overhead)/len(coefficients))
            self.number_of_subcircuits = len(coefficients)
            
            if self.shots != int((self.original_shots*self.overhead)/len(coefficients)):
                raise ValueError(f"{self.shots} != {int((self.original_shots*self.overhead)/len(coefficients))}")
            
            # remove return to actually run stuff following debug
        return subexperiments

    def Transpile(self, circuit):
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
        if self.verbose:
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
            service = QiskitRuntimeService(token = self.token, channel = self.channel, instance=self.instance)
            
            if self.device == 'real' and self.backend_name == 'default':
                #print('Default Backend')
                
                backend = service.least_busy(operational=True, 
                                             simulator=False, 
                                             min_num_qubits=127)
                self.backend = backend
                self.backend_name = backend.name
                
                print(f'Default ({self.backend_name}) Backend')
                
            else:
                service = QiskitRuntimeService(token = self.token, channel = self.channel, instance=self.instance)
                try:
                    backend = service.backend(self.backend_name)
                    self.backend = backend
                    self.backend_name = backend.name
                    
                    print(f'Specific ({self.backend_name}) Backend')
                    
                except Exception as e:
                   raise ValueError(f'Invalid Backend: {self.backend_name}') from e
        
  
        if self.verbose:
            print("Transpiling")
            
        if self.distributed:
            # Transpile
            if self.verbose:
                print("Finding disjoint alpha/beta chains")

            alpha_layout = get_linear_physical_layout(self.num_orbitals, backend=backend)
            beta_layout = alpha_layout
            # beta_layout = get_linear_physical_layout(
            #     self.num_orbitals, backend=backend, exclude=set(alpha_layout)
            # )

            if self.verbose:
                print("Generating preset pass managers")
            a_pass_manager = generate_preset_pass_manager(backend=backend, optimization_level=self.optimization_level, initial_layout=alpha_layout)
            b_pass_manager = generate_preset_pass_manager(backend=backend, optimization_level=self.optimization_level, initial_layout=beta_layout)

            if self.verbose:
                print("Running qiskit.PRE_INIT")
            a_pass_manager.pre_init = ffsim.qiskit.PRE_INIT
            b_pass_manager.pre_init = ffsim.qiskit.PRE_INIT

            pass_managers = {0:a_pass_manager,1:b_pass_manager}

            if self.verbose:
                print("Defining subexperiments")
                isa_subexperiments = {}
                def callback_fn():
                    print("Pass complete")
                for label, partition_subexpts in circuit.items():
                    print(f"Running {label} with {len(partition_subexpts)} circuits")
                    isa_subexperiments[label] = pass_managers[label].run(partition_subexpts, num_processes=self.transpile_num_processes)
                    #isa_subexperiments[label] = pass_managers[label].run(partition_subexpts, callback=callback_fn)
            else:
                
                isa_subexperiments = {label: pass_managers[label].run(partition_subexpts, num_processes=self.transpile_num_processes)
                    for label, partition_subexpts in circuit.items()
                }
                
            if self.savecircuits:
                listedqc = list(isa_subexperiments.values())
                with open(f"{self.general_name}_alpha.qpy",'wb') as qpyfile:
                    qpy.dump(listedqc[0],qpyfile)
                with open(f"{self.general_name}_beta.qpy",'wb') as qpyfile:
                    qpy.dump(listedqc[1],qpyfile)
                

                           
            self.gatecounts_alpha = dict(isa_subexperiments[0][0].count_ops())
            self.gatecounts_beta = dict(isa_subexperiments[1][0].count_ops())
            
            self.two_qubit_depth_alpha = isa_subexperiments[0][0].depth(lambda instr: len(instr.qubits)==2)
            self.two_qubit_depth_beta = isa_subexperiments[1][0].depth(lambda instr: len(instr.qubits)==2)
            
            self.two_qubit_depth = max(self.two_qubit_depth_alpha, self.two_qubit_depth_beta)
            
            depth_alpha = isa_subexperiments[0][0].depth()
            depth_beta = isa_subexperiments[1][0].depth()
            self.depth = max(depth_alpha, depth_beta)
            self.two_qubit_count_alpha = isa_subexperiments[0][0].num_nonlocal_gates()
            self.two_qubit_count_beta = isa_subexperiments[1][0].num_nonlocal_gates()
            self.two_qubit_count = self.two_qubit_count_alpha + self.two_qubit_count_beta            
            self.gatecounts = self._combine_dicts(self.gatecounts_alpha, self.gatecounts_beta)

            savemeta = {'coefficients': self.coefficients,
                        'gatecounts': self.gatecounts,
                        'gatecounts_alpha': self.gatecounts_alpha,
                        'gatecounts_beta': self.gatecounts_beta,
                        'overhead': self.overhead,
                        'cuts': self.cuts,
                        'n_qubits': self.num_qubits,
                        'depth': self.depth,
                        'two_qubit_depth': self.two_qubit_depth,
                        'lowest_cost': self.lowest_cost, 
                        'two_qubit_count': self.two_qubit_count,
                        'two_qubit_count_alpha': self.two_qubit_count_alpha,
                        'two_qubit_count_beta': self.two_qubit_count_beta,
                        'shots_per_subcircuit':self.shots,
                        'original_shots':self.original_shots,
                        'number_of_subcircuits':self.number_of_subcircuits
                       }
            
            with open(f'{self.general_name}_meta.json', 'w') as file:
                json.dump(savemeta, file)                

            if self.verbose:
                print("Returning subexperiments")
            return isa_subexperiments
        
        else:
            if self.verbose:
                print("Finding layout")
            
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

            if self.savecircuits:
                with open(f"{self.general_name}.qpy",'wb') as qpyfile:
                    qpy.dump(isa_circuit,qpyfile)
                
                ax = plot_circuit_layout(isa_circuit, self.backend,'physical')
                ax.tight_layout()
                ax.savefig(f"{self.general_name}_couplingmap.png",dpi=300,bbox_inches='tight')
                # plt.show()     
                
            
            self.gatecounts = dict(isa_circuit.count_ops())
            self.depth = isa_circuit.depth()
            self.two_qubit_depth = isa_circuit.depth(lambda instr: len(instr.qubits)==2)
            self.two_qubit_count = isa_circuit.num_nonlocal_gates()
                
            # print(f"Gate counts (w/ pre-init passes): {isa_circuit.count_ops()}")
            if self.verbose:
                print("Returning subexperiments")
                
     
            with open(f'{self.general_name}_meta.json', 'w') as file:
                json.dump({'gatecounts': self.gatecounts,
                           'n_qubits': self.num_qubits,
                           'depth': self.depth,
                           'two_qubit_depth': self.two_qubit_depth,
                           'two_qubit_count': self.two_qubit_count,
                           'shots':self.shots
                          }, file)          
            return isa_circuit

    def _write_job_metadata(self, extra):
        """Write <general_name>_job_metadata.json (job ids, labels, settings, versions).

        Called once right after submission, so the job ids are on disk even if result() fails,
        and again after the results are in."""
        path = f"{self.general_name}_job_metadata.json"
        meta = {}
        if os.path.exists(path):
            with open(path) as f:
                meta = json.load(f)
        meta.update(extra)
        with open(path, 'w') as f:
            json.dump(meta, f, indent=2, default=str)

    def _base_run_metadata(self):
        meta = {
            'general_name': self.general_name,
            'method': 'dLUCJ' if self.distributed else 'LUCJ',
            'system': self.name,
            'basis': self.basisset,
            'layers': self.layers,
            'pattern': self.pattern,
            'device': self.device,
            'backend_name': self.backend_name,
            'num_orbitals': self.num_orbitals,
            'nelec': [self.num_elec_a, self.num_elec_b],
            'original_shots': self.original_shots,
            'optimization_level': self.optimization_level,
            'enable_measure_twirling': self.enable_measure_twirling,
            'submitted_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
            'package_versions': _package_versions(),
            'dlucj_repo_commit': _repo_commit(),
        }
        if self.distributed:
            meta.update({
                'shots_per_subexperiment': self.shots,
                'number_of_subexperiments': len(self.coefficients),
                'qpd_num_samples': self.qpd_num_samples,
                'sampling_overhead': self.overhead,
                'cuts': self.cuts,
                'coefficients': self.coefficients,
                'coefficient_types': self.coefficient_types,
                'subcircuit_qubits': {'alpha (label 0)': list(range(self.num_orbitals)),
                                      'beta (label 1)': list(range(self.num_orbitals, 2 * self.num_orbitals))},
                'bitstring_layout': 'beta|alpha: alpha bits are the rightmost num_orbitals characters (ffsim order)',
            })
        return meta

    def _save_raw_registers(self, label, half, results):
        """Save every classical register of one half's subexperiments, unprocessed.

        <general_name>_raw_registers_alpha.npz / _beta.npz, keys per subexperiment i:
          subexp{i:04d}_observable_measurements           packed uint8 (shots, bytes), BitArray layout
          subexp{i:04d}_observable_measurements_num_bits
          subexp{i:04d}_qpd_measurements                  (empty with num_bits 0 if the subexperiment has none)
          subexp{i:04d}_qpd_measurements_num_bits
        plus coefficients, coefficient_types, half, partition_label, qubits and job_id.
        Rebuild a register with qiskit.primitives.BitArray(arr, num_bits)."""
        arrays = {}
        for i, pub in enumerate(results):
            for reg in (OBS_REGISTER, QPD_REGISTER):
                bits = _register_bits(pub.data, reg)
                if bits is None:
                    arrays[f'subexp{i:04d}_{reg}'] = np.zeros((0, 0), dtype=np.uint8)
                    arrays[f'subexp{i:04d}_{reg}_num_bits'] = np.int64(0)
                else:
                    arrays[f'subexp{i:04d}_{reg}'] = bits.array
                    arrays[f'subexp{i:04d}_{reg}_num_bits'] = np.int64(bits.num_bits)
        n = self.num_orbitals
        qubits = range(n) if label == 0 else range(n, 2 * n)
        path = f"{self.general_name}_raw_registers_{half}.npz"
        np.savez_compressed(path,
                            half=np.array(half), partition_label=np.int64(label),
                            qubits=np.array(list(qubits)),
                            job_id=np.array(str(self._jobs_info[half]['job_id'])),
                            coefficients=np.array(self.coefficients),
                            coefficient_types=np.array(self.coefficient_types),
                            num_subexperiments=np.int64(len(results)),
                            **arrays)
        return path

    def RunDevice(self):
        circuit = self.Circuit()
        circuit = self.Transpile(circuit)
        if self.distributed:
            halves = {0: 'alpha', 1: 'beta'}
            if set(circuit.keys()) != {0, 1}:
                raise RuntimeError(f"expected partition labels 0 (alpha) and 1 (beta), got {sorted(circuit.keys())}")
            session_id = None
            if self.device == 'statevector':
                # StatevectorSampler raises "cannot handle mid-circuit measurements" on the QPD
                # subexperiments, so sample them with Aer's statevector method. The two halves get
                # different seeds: their shots must be independent, since they are paired by index.
                sim = AerSimulator(method='statevector')
                jobs = {}
                for label in (0, 1):
                    sampler = AerSampler(default_shots=self.shots, seed=42 + 1_000_003 * label,
                                         options=dict(backend_options=dict(method='statevector')))
                    jobs[label] = sampler.run(transpile(list(circuit[label]), sim, optimization_level=0),
                                              shots=self.shots)

            else:

                with Batch(backend=self.backend) as batch:
                    sampler = Sampler(mode=batch)
                    if self.enable_measure_twirling:
                        sampler.options.twirling.enable_measure = True
                    # Submit alpha (label 0) before beta (label 1).
                    jobs = {
                        label: sampler.run(circuit[label], shots=self.shots)
                        for label in (0, 1)
                    }
                session_id = batch.session_id

                # Batch session id (kept for the existing retrieval scripts). In local
                # (fake-backend) mode there is no session id.
                if session_id is not None:
                    with open(f"{self.general_name}_jobid.txt",'w') as file:
                        file.write(str(session_id))

            # Job ids with their alpha/beta labels, on disk before waiting for results.
            # (service.jobs(session_id=...) lists newest first, so never infer alpha from position.)
            self._jobs_info = {halves[label]: dict(partition_label=label, **_job_info(job))
                               for label, job in jobs.items()}
            self._write_job_metadata({**self._base_run_metadata(),
                                      'batch_session_id': session_id,
                                      'jobs': self._jobs_info,
                                      'status': 'submitted'})

            a_res = jobs[0].result()
            b_res = jobs[1].result()

            raw_files = {half: self._save_raw_registers(label, half, res)
                         for label, half, res in ((0, 'alpha', a_res), (1, 'beta', b_res))}

            # Corrected recombination: c_i times the per-shot QPD sign. This is the SQD input.
            bitstring_matrix_full, probs_arr_full = recombine_qpd_subexperiments(
                a_res, b_res, self.coefficients, signed=True)
            np.savez(f'{self.general_name}_signed_counts.npz',
                     bitstring_matrix_full=bitstring_matrix_full, probs_arr_full=probs_arr_full,
                     recombination=np.array('signed: weight c_i*(-1)^parity(qpd_alpha+qpd_beta), summed and normalised; entries can be negative'))

            # Legacy recombination (c_i only, no QPD sign), written under the old file name so that
            # <name>_counts.npz means the same thing for every dLUCJ run, old and new, and the
            # drivers that test for it still see the run as done. Do not use it for SQD.
            bm_unsigned, p_unsigned = recombine_qpd_subexperiments(
                a_res, b_res, self.coefficients, signed=False)
            np.savez(f'{self.general_name}_counts.npz',
                     bitstring_matrix_full=bm_unsigned, probs_arr_full=p_unsigned,
                     recombination=np.array('unsigned legacy: weight c_i only, QPD sign omitted; do not use for SQD, see _signed_counts.npz'))

            self._write_job_metadata({
                'status': 'completed',
                'completed_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
                'files': {'raw_registers_alpha': os.path.basename(raw_files['alpha']),
                          'raw_registers_beta': os.path.basename(raw_files['beta']),
                          'signed_counts (SQD input)': f'{self.general_name}_signed_counts.npz',
                          'unsigned_counts (legacy, not for SQD)': f'{self.general_name}_counts.npz',
                          # _meta.json (gate counts) is written by Transpile for fake/real devices only
                          'transpile_meta': (f'{self.general_name}_meta.json'
                                             if os.path.exists(f'{self.general_name}_meta.json') else None)},
                'distinct_bitstrings': int(len(probs_arr_full)),
                'negative_weight_fraction_signed': float(np.mean(probs_arr_full < 0)),
            })

        else:
            if self.device == 'statevector':
                # Initialize ffsim Sampler
                # Statevector
                sampler = ffsim.qiskit.FfsimSampler(default_shots=self.shots, seed=42)
                # Form PUB, submit job, retrieve job result, and extract first (and only) PUB result
                job = sampler.run([circuit])

            else:
                sampler = Sampler(mode=self.backend)
                if self.enable_measure_twirling:
                    sampler.options.twirling.enable_measure = True
                job = sampler.run([circuit],shots=self.shots)#,shots=200_000)


            with open(f"{self.general_name}_jobid.txt",'w') as file:
                file.write(str(job.job_id()))
            self._write_job_metadata({**self._base_run_metadata(),
                                      'shots': self.shots,
                                      'job': _job_info(job),
                                      'status': 'submitted'})


            bitstring_matrix_full, probs_arr_full = bit_array_to_arrays(job.result()[0].data.meas)

            np.savez(f'{self.general_name}_counts.npz', bitstring_matrix_full=bitstring_matrix_full, probs_arr_full=probs_arr_full)
            self._write_job_metadata({
                'status': 'completed',
                'completed_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
                'files': {'counts': f'{self.general_name}_counts.npz',
                          'transpile_meta': (f'{self.general_name}_meta.json'
                                             if os.path.exists(f'{self.general_name}_meta.json') else None)},
                'distinct_bitstrings': int(len(probs_arr_full)),
            })

        # Set these so we can postprocess right after a run (PostprocessFulqrum needs both)
        self.bitstring_matrix_full = bitstring_matrix_full
        self.probs_arr_full = probs_arr_full


    def PostprocessFulqrum(self):
        """
        Use Fulqrum
        """
        from dlucj.fulqum_sqd import diagonalize_fermionic_hamiltonian
        if self.bitarraypath is not None:
            counts = np.load(self.bitarraypath,allow_pickle=True)
            self.bitstring_matrix_full = counts['bitstring_matrix_full']
            self.probs_arr_full = counts['probs_arr_full']
            
        # Fulqrum's own orbital-index convention has orbital 0 first: Subspace.get_orbital_occupancies()
        # on the HF bitstring "0"*(N-k)+"1"*k returns orbitals 0..k-1 occupied, not the last k. The initial
        # prior here must match that, or the very first recover_configurations() call is graded backwards.
        occ_a = np.zeros(self.num_orbitals,dtype=int)
        occ_a[:self.num_elec_a] = np.ones(self.num_elec_a,dtype=int)
        occ_b = np.zeros(self.num_orbitals,dtype=int)
        occ_b[:self.num_elec_b] = np.ones(self.num_elec_b,dtype=int)
        current_occupancies = [occ_a,occ_b]
        
        # dLUCJ weights are a QPD quasi-probability and can be negative; LUCJ weights are not.
        # self.negative_weights picks how they become sampling weights ('clip' = original behaviour).
        probs_arr_full = self.probs_arr_full
        bitstring_matrix_full = self.bitstring_matrix_full
        
        probs_arr_full = quasi_to_probabilities(probs_arr_full, mode=self.negative_weights)
        bitstring_matrix_full = [''.join(row.astype(int).astype(str)) for row in bitstring_matrix_full]
        
        sqd_result = diagonalize_fermionic_hamiltonian(
            self.nuclear_repulsion_energy,
            self.hcore,
            self.eri,
            bitstring_matrix_full,
            probs_arr_full,
            current_occupancies=current_occupancies,
            samples_per_batch=self.samples_per_batch,
            norb=self.num_orbitals,
            nelec=(self.num_elec_a,self.num_elec_b),
            num_batches=self.num_batches,
            max_iterations=self.max_iterations,
            carryover_threshold=self.carryover_threshold,
            seed=self.sqd_seed
        )

        # self.total_energy/self.subspace_dimension keep their existing meaning (the final
        # iteration's result) so every existing caller of __call__ is unaffected. The fuller
        # min/mean/std/max-subspace stats are exposed as new attributes for callers that want them.
        self.sqd_result = sqd_result
        self.total_energy, self.subspace_dimension = sqd_result.final_energy, sqd_result.final_subspace_dimension
        self.min_energy, self.min_subspace_dimension = sqd_result.min_energy, sqd_result.min_subspace_dimension
        self.mean_energy, self.std_energy = sqd_result.mean_energy, sqd_result.std_energy
        self.max_subspace_dimension = sqd_result.max_subspace_dimension
        # Sparse CI state for the final iteration's winning batch (see FulqrumCIState -- NOT a
        # dense alpha x beta grid like qiskit's SCIState, since RAMPS keeps a general subset of
        # (alpha, beta) pairs). Exposed as .sci_state so callers can save it the same way as the
        # PySCF/Dice SCIResult.sci_state, i.e. self.sci_state.save(path).
        self.sci_state = sqd_result.final_ci_state
            
    def Postprocess(self):
        """
        
        """
        if self.bitarraypath is not None:
            counts = np.load(self.bitarraypath,allow_pickle=True)
            self.bitstring_matrix_full = counts['bitstring_matrix_full']
            # The PySCF/Dice path builds the BitArray from the strings only; weights are not used.
            
        self.bit_array = BitArray.from_bool_array(self.bitstring_matrix_full)
    
        
        if self.spin_sq == 0:
            self.symmetrize_spin = True
        else:
            self.symmetrize_spin = False
            
        # Pass options to the built-in eigensolver. If you just want to use the defaults,
        # you can omit this step, in which case you would not specify the sci_solver argument
        # in the call to diagonalize_fermionic_hamiltonian below.
        s = self.spin_sq / 2
        total_spin = s * (s + 1)
        
        print(f"n_jobs={self.n_jobs}")
        print(f"S={s}")
        print(f"S*(S+1)={total_spin}")
        if self.n_jobs == 1 or self.n_jobs == None:
            print("Using PySCF")
            from qiskit_addon_sqd.fermion import solve_sci_batch
            sci_solver = partial(solve_sci_batch, spin_sq=total_spin)
        else:
            print("Using DICE")
            from qiskit_addon_dice_solver import solve_sci_batch
            from dlucj.dice_launcher import install as install_dice_launcher
            install_dice_launcher()
            sci_solver = partial(solve_sci_batch, spin_sq=total_spin, mpirun_options= ["-np", f"{self.n_jobs}"],temp_dir=self.temp_dir,clean_temp_dir=self.clean_temp_dir)
            print(f"Running in {self.temp_dir}")
        # List to capture intermediate results
        result_history = []
        
        
        def callback(results: list[SCIResult]):
            result_history.append(results)
            iteration = len(result_history)
            print(f"Iteration {iteration}")
            for i, result in enumerate(results):
                print(f"\tSubsample {i}")
                print(f"\t\tEnergy: {result.energy + self.nuclear_repulsion_energy}")
                print(f"\t\tSubspace dimension: {np.prod(result.sci_state.amplitudes.shape)}")
        try:
        
            self.result = diagonalize_fermionic_hamiltonian(
                self.hcore,
                self.eri,
                self.bit_array,
                samples_per_batch=self.samples_per_batch,
                norb=self.num_orbitals,
                nelec=(self.num_elec_a,self.num_elec_b),
                num_batches=self.num_batches,
                energy_tol=self.energy_tol,
                occupancies_tol=self.occupancies_tol,
                max_iterations=self.max_iterations,
                sci_solver=sci_solver,
                symmetrize_spin=self.symmetrize_spin,
                carryover_threshold=self.carryover_threshold,
                callback=callback,
                seed=self.sqd_seed
            )        
        except ValueError as e:
            print(f"ValueError {e}")
            # if the above fails, give the HF wave function as an initial guess
            # qiskit-addon-sqd occupancies are indexed by orbital (orbital 0 first, like
            # SCIResult.orbital_occupancies), so HF occupies the FIRST n orbitals. This used
            # occ[-n:] (the highest orbitals) until 2026-12-01.
            # Always pass the initial occupancy, just in case
            occ_a = np.zeros(self.num_orbitals,dtype=int)
            occ_a[:self.num_elec_a] = np.ones(self.num_elec_a,dtype=int)
            occ_b = np.zeros(self.num_orbitals,dtype=int)
            occ_b[:self.num_elec_b] = np.ones(self.num_elec_b,dtype=int)            
            
            self.result = diagonalize_fermionic_hamiltonian(
                self.hcore,
                self.eri,
                self.bit_array,
                samples_per_batch=self.samples_per_batch,
                norb=self.num_orbitals,
                nelec=(self.num_elec_a,self.num_elec_b),
                num_batches=self.num_batches,
                energy_tol=self.energy_tol,
                occupancies_tol=self.occupancies_tol,
                max_iterations=self.max_iterations,
                sci_solver=sci_solver,
                symmetrize_spin=self.symmetrize_spin,
                carryover_threshold=self.carryover_threshold,
                callback=callback,
                initial_occupancies=(occ_a,occ_b), # Pass the HF guess
                seed=self.sqd_seed
            )              
        self.result_history = result_history

    def __call__(self,
                 runjobs=False, 
                 postprocess=False,
                 bitarraypath=None,
                 fcidump_file=None,
                 usefulqrum=False
                ):
        """
        Run the algorithm 
        
        parameters
        ----------
        runjobs: bool (default = False)
            Run the jobs in backend
            
        postprocess: bool (default = False)
            Postprocess the data
            
        JobID: str (default = None)
            job_id from a Qiskit runtime job 
            
        bitarraypath: str (default = None)
            Path to stored bit arrays
            
        fcidump_file: str (default = None)
            FCIDUMP file

        usefulqrum: bool (default = False)
            Use Fulqrum instead of normal PySCF/DICE solvers
        
        """
        # Initiali parameters
        self.runjobs=runjobs
        self.postprocess=postprocess
        self.bitarraypath=bitarraypath
        self.fcidump_file=fcidump_file
        self.usefulqrum=usefulqrum
        
            
        # Initialize PySCF 
        self.Initialize()


        # Case A: if both runjobs and postprocess is true, run the full process
        # Case B: if runjobs is true and postprocess is false, just send the jobs
        # Case C: if runjobs is false and postprocess is true, just postprocess

        # Build circuit and/or run device only if runjobs=True
        if self.runjobs and self.bitarraypath is None:
            self.RunDevice()
        
        # Postprocess only if postprocess=True
        if self.postprocess and (self.bitarraypath is not None or self.runjobs):
            if self.usefulqrum:
                self.PostprocessFulqrum()
                return self.total_energy, self.subspace_dimension
            else:
                self.Postprocess()
                return self.result_history, self.general_name

        else:
            return self.general_name


