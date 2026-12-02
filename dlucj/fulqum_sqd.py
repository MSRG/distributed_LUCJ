#!/usr/bin/env python
from collections import OrderedDict
from dataclasses import dataclass
from fulqrum.convert.integrals import integrals_to_fq_fermionic_op
from fulqrum.core.sqd import ( postselect_by_hamming_right_and_left, subsample, recover_configurations, get_carryover_full_strs)
from fulqrum.core import Subspace
from fulqrum.ramps import ramps_restricted_simple
import fulqrum as fq
import primme
import json
import numpy as np
import pyscf
import pyscf.mcscf
import scipy.sparse.linalg as spla
from scipy.sparse.linalg import LinearOperator
import time
import warnings
warnings.filterwarnings("ignore")

@dataclass
class SQDEnergyResult:
    """Cross-iteration summary of the SQD batch loop's per-iteration best-of-K results.

    final/min/mean/std are over the num_batches-best energy of each of the max_iterations outer
    iterations (i.e. each entry already had the within-iteration best-of-K selection applied).
    final_subspace_dimension and min_subspace_dimension are the dimension belonging to that same
    final/min-energy iteration (what CI space size produced that reported energy); max_subspace_dimension
    is the true largest subspace dimension explored anywhere in the run, independent of energy --
    useful for reporting the actual compute/memory ceiling of the run, since subspace dimension
    generally grows as carryover accumulates across iterations and isn't necessarily largest at
    the min- or final-energy iteration.
    """
    final_energy: float
    min_energy: float
    mean_energy: float
    std_energy: float
    final_subspace_dimension: int
    min_subspace_dimension: int
    max_subspace_dimension: int
    final_ci_state: "FulqrumCIState | None" = None


@dataclass
class FulqrumCIState:
    """Sparse CI expansion of the final iteration's winning batch (for reproducibility).

    Unlike qiskit's SCIState, this is NOT a dense alpha x beta grid: RAMPS trims the subspace down
    to a general subset of (alpha, beta) pairs, not every combination of the kept alpha/beta
    half-strings, so amplitudes[k] is the amplitude of the pair (alpha_strs[k], beta_strs[k]) --
    one entry per kept determinant pair, never an M x N product. Building a dense SCIState here
    would wrongly imply zero amplitude for pairs Fulqrum never evaluated.
    """
    alpha_strs: np.ndarray
    beta_strs: np.ndarray
    amplitudes: np.ndarray
    norb: int
    nelec: tuple

    def save(self, filename):
        """Save to an .npz file (same call signature as qiskit's SCIState.save, sparse layout)."""
        np.savez(filename, alpha_strs=self.alpha_strs, beta_strs=self.beta_strs,
                 amplitudes=self.amplitudes, norb=self.norb, nelec=self.nelec)

    @classmethod
    def load(cls, filename):
        with np.load(filename) as data:
            return cls(data["alpha_strs"], data["beta_strs"], data["amplitudes"],
                        norb=int(data["norb"]), nelec=tuple(data["nelec"]))


def unique_alpha_beta_combined(bitstrings):
    """A utility function for getting unique alpha and beta halves from full bitstrings.

    Args:
        bitstrings (list[str]): A list of full bitstrings consisting of both alpha and beta parts.

    Returns:
        A dictionary with combined unique ``alpha`` and ``beta`` half strings.
    """
    if not bitstrings:
        return OrderedDict()

    unique_ab = OrderedDict()
    num_spatial_orb = len(bitstrings[0]) // 2

    for bs in bitstrings:
        a = bs[num_spatial_orb:]
        b = bs[:num_spatial_orb]

        unique_ab[a] = 1
        unique_ab[b] = 1

    return unique_ab

# def diagonalize_fermionic_hamiltonian(
#     nuclear_repulsion_energy,
#     hcore,
#     eri,
#     bit_array,
#     prob_array,
#     norb,
#     nelec,
#     samples_per_batch = 5000,
#     num_batches=5,
#     max_iterations=10,
#     carryover_threshold=1e-4,
#     current_occupancies=None,
#     tol=1e-5):        
def diagonalize_fermionic_hamiltonian(
    nuclear_repulsion_energy,
    hcore,
    eri,
    bit_array,
    prob_array,
    norb,
    nelec,
    samples_per_batch = 5000,
    num_batches=5,
    max_iterations=10,
    carryover_threshold=1e-10,
    current_occupancies=None,
    tol=1e-10,
    seed=None): 
    fermionic_op = integrals_to_fq_fermionic_op( one_body_integrals=hcore, two_body_integrals=eri)
    fulqrum_operator = fermionic_op.extended_jw_transformation()


    num_elec_a, num_elec_b = nelec



    
    carryover_full_strs = []
    S = None  # Subspace
        # options
    # seed=None keeps the old (irreproducible) behaviour; pass an int to make a run repeatable.
    # It drives every recovery and batch draw below.
    rng = np.random.default_rng(seed)
    iteration_energies = []
    iteration_subspace_dims = []
    final_ci_state = None  # populated from the last iteration's winning batch only
    for ni in range(max_iterations):
        iter_start = time.perf_counter()
        print(f"ITERATION {ni}")
        if current_occupancies is None:
            # If we don't have average orbital occupancy information, simply postselect
            # bitstrings with the correct numbers of spin-up and spin-down electrons
            bitstrings, probs = postselect_by_hamming_right_and_left(
                bit_array, prob_array, num_elec_a, num_elec_b
            )
        else:
            # If we do have average orbital occupancy information, use it to refine the
            # full set of noisy configurations
            bitstrings, probs = recover_configurations(
                bit_array,
                prob_array,
                current_occupancies[0].astype(np.float64),  # occs_a
                current_occupancies[1].astype(np.float64),  # occs_b
                num_elec_a,
                num_elec_b,
                rng.integers(0,np.iinfo(np.int32).max),
            )
            
        subsamples = [
            subsample(bitstrings, probs, min(len(bitstrings), len(bitstrings)), rng.integers(0,np.iinfo(np.int32).max))
            for _ in range(num_batches)
        ]

        best_energy = None
        best_occupancies = None
        best_carryover = None
        best_subspace_dimension = None
        best_S_out = None
        best_amplitudes = None
        for batch_idx, batch in enumerate(subsamples):
            print(">>BATCH", batch_idx)

            hs_start = time.perf_counter()
    
            # In this tutorial, we include half strings with the following precedence
            # Hartree-Fock state (always include) > carryover (from previous round) > recovered samples.
            # We add bitstrings in a dictionary as it preserves order and also filters out duplicates.
            half_strs_dict = OrderedDict()
    
            # Add hartree-fock state
            hartree_fock_state = "0" * (norb - num_elec_a) + "1" * num_elec_a
            half_strs_dict[hartree_fock_state] = 1
    
            # Add carry-overs
            # First, we split carryover full strs into unique alpha and beta halves
            unique_ab_co = unique_alpha_beta_combined(carryover_full_strs)
            for bs in unique_ab_co.keys():
                half_strs_dict[bs] = 1
    
            # Add recovered bitstrings
            unique_ab_recovered = unique_alpha_beta_combined(batch)
            for bs in unique_ab_recovered.keys():
                half_strs_dict[bs] = 1
    
            half_strs = list(half_strs_dict.keys())
            print("  num total half strs: ", len(half_strs))
    
            # We will use a subset of accumulated half strings in the Subspace construction
            # defined by the `samples_per_batch` parameter. For this tutorial, the subspace
            # dimension will be samples_per_batch x samples_per_batch
            half_strs = half_strs[:samples_per_batch]
            print("  num selected half strs: ", len(half_strs))
            half_strs.sort()  # fq.Subspace() also sorts bitstrings, so can be skipped.
    
            hs_end = time.perf_counter()
            print(f"  Half strs construction took: {hs_end - hs_start:.4f} seconds")
    
            s_start = time.perf_counter()
            S = fq.Subspace([half_strs, half_strs])
            s_end = time.perf_counter()
            print(f"  Subspace construction took: {s_end - s_start:4f} seconds")
            subspace_dimension = len(half_strs) ** 2
            print(
                f"  Subspace dimension: {len(half_strs)} x {len(half_strs)} = {subspace_dimension:_}"
            )

            # ***RAMPS***
            start = fq.Bitset(S.get_n_th_bitstring(0))
            print(f"RAMPS starting bitset: {start}")

            target_subspace = Subspace([[S.get_n_th_bitstring(0)]])
            target_sub_H = fq.SubspaceHamiltonian(fulqrum_operator, target_subspace)
            diag = target_sub_H.diagonal_vector()
            target_energy = diag[0]
            print(f"target energy: {target_energy}")

            st = time.perf_counter()
            ramps_trim_tol = 1e-14
            num_ramps_recursion = 3
            print(f"RAMPS num recursion = {num_ramps_recursion}")
            print(f"RAMPS trimming with tol={ramps_trim_tol}")
            S_out = ramps_restricted_simple(
                target_sub_H,       # was: fulqrum_operator
                target_subspace,
                target_energy,
                S,
                num_ramps_recursion,
                tol=ramps_trim_tol,
            )
#           S_out = ramps_restricted_simple(
#               fulqrum_operator,
#               target_subspace,
#               target_energy,
#               S,
#               num_ramps_recursion,  # heuristic parameter; start with 2, then maybe 3
#               tol=ramps_trim_tol,  # heuristic parameter
#           )
            print(f"RAMPS took: {time.perf_counter()-st:.4f} seconds")
            print(f"RAMPS num selected bitstrings: {S_out.size()}")
            # *** END RAMPS ***

            # Construct projected Hamiltonian         
            proj_start = time.perf_counter()
            Hsub = fq.SubspaceHamiltonian(fulqrum_operator, S_out)
            print(
                f"  SubspaceHamiltonian construction took: {time.perf_counter()-proj_start:.4f} seconds"
            )
            print(f"  Num groups [old]: {Hsub.num_groups}")

            # Convert the SubspaceHamiltonian into a CSR format sparse matrix,
            # which will also be wrapped in a LinearOperator for faster eigensolving.
            # Hsub_csr_linop = Hsub.to_csr_linearoperator_fast(verbose=True)
            # Hsub_csr_linop = Hsub.to_csr_linearoperator_fast()
            proj_end = time.perf_counter()
            print(f"  Operator projection took: {proj_end - proj_start:4f} seconds")
    
            # total_bytes = Hsub_csr_linop.memory_size
            # total_bytes = Hsub.memory_size
            # total_mega_bytes = total_bytes / (1024 * 1024)
            # print(f"  CSR matrix memory: {total_mega_bytes:.6f} MBs")

            # Constructing a simple initial guess vector
            v0_start = time.perf_counter()
            diag_vec = Hsub.diagonal_vector()
            min_idx = np.where(diag_vec == diag_vec.min())[0]
            #v0 = np.zeros(Hsub_csr_linop.shape[0], dtype=Hsub.dtype)  # was: len(S)
            v0 = np.zeros((len(S_out), 1), dtype=Hsub.dtype)
            v0[min_idx] = 1
            v0_end = time.perf_counter()
            print(
                f"  Initial guess vector v0 construction took: {v0_end - v0_start:.4f} seconds"
            )

            # ***RAMPS***
            # Do preconditioning
            eps = np.finfo(np.float64).eps

            def apply_precond(x):
                # From: https://github.com/primme/primme/blob/be98a9f6a22e30a9461f467cad3fcf5b37188315/Python/examples.py#L100-L108
                if x.ndim == 1:
                    return x / diag_vec
                shifts = primme.get_eigsh_param("ShiftsForPreconditioner")
                y = np.copy(x)
                for i in range(x.shape[1]):
                    denom = diag_vec - shifts[i]
                    denom = np.where(
                        np.abs(denom) < 1e-10, 1e-10 * np.sign(denom + eps), denom
                    )  # avoid divide by zero
                    y[:, i] = x[:, i] / denom
                return y

            n = len(S_out)
            print(f"n={n}")
            OPinv = LinearOperator((n, n), matvec=apply_precond, dtype=float)

            # ------------------------------------------
            # Residual Norm-based convergence condition
            # ------------------------------------------
            # sqrt(tol) = 1e-5 by default, matching PySCF's Davidson (residual tolerance sqrt(conv_tol)
            # with conv_tol 1e-10) and Dice (davidsonTol 1e-5); was a hard-coded 1e-3
            residual_norm = np.sqrt(tol)
            print(f"Residual norm: {residual_norm}")

            # Convergence test for eigensolver
            def _conv(eval, evec, resNorm):
                if resNorm < residual_norm:
                    return True
                return False

            # ***END RAMPS**

            # Compute the eigenvalues and eigenvectors to find the energy
            print("  Starting eigensolving ...")
            method = "PRIMME_LOBPCG_OrthoBasis"
            print(f"  PRIMME method: {method}")
            start = time.perf_counter()
            eigvals, eigvecs = primme.eigsh(
                # Hsub_csr_linop,
                Hsub,
                k=1,
                which="SA",
#                tol=tol,
                v0=v0,
                method=method,
#                maxiter=10 * Hsub_csr_linop.shape[0],  # explicit cap, was implicit 10*len(S)
                OPinv=OPinv,
                convtest=_conv
            )                
            # eigvals, eigvecs = spla.eigsh(
            #     Hsub_csr_linop,  # use `Hsub` for the matrix-free mode. Memory-efficient but slower.
            #     k=1,
            #     which="SA",
            #     tol=tol,
            #     v0=v0,
            # )
            end = time.perf_counter()
            # float, not the 1-element eigvals array: callers json.dump it and write it as text
            total_energy = float(eigvals[0]) + nuclear_repulsion_energy
            print(f"  Eigensolving took: {end - start:.4f} seconds")
            print(f"  Electronic Energy: {eigvals}")
            print(f"  Total Energy: {total_energy}")
            
            eigvecs = eigvecs.ravel()
    
            # Subspace class has a method named `get_orbital_occupancies()` to compute
            # electron orbital occupancies from the eigenvector and subspace bitstrings.
            # The method accepts probabilities, and thus, we must do |amplitude| ^ 2.
            # Returns alpha and beta occupanices as a length-2 tuple in the order
            # ([a0 ... aN], [b0 ... bN]).
            current_occupancies = S_out.get_orbital_occupancies(
                probs=np.abs(eigvecs) ** 2, norb=norb
            )
    
            # Next, we get important bitstrings to include (carryover to) in the next round.
            # Important bitstrings are the ones with |amplitude| > threshold.
            # It is a must to provide |amplitude|, i.e., np.abs(eigenvector) to the function.
            # The function returns a list of length-2 tuples, where the first element of the tuple
            # is the full bitstrings, and the second element is its weight (|amplitude|).
            # The list is also sorted in the descending order of |amplitude|.
            carryover_full_strs_and_weights = get_carryover_full_strs(
                S_out, np.abs(eigvecs), carryover_threshold
            )
    
            carryover_full_strs = [item[0] for item in carryover_full_strs_and_weights]

            print(f"  num carryover full strs: {len(carryover_full_strs)}")

            if best_energy is None or total_energy < best_energy:
                best_energy = total_energy
                best_occupancies = current_occupancies
                best_carryover = carryover_full_strs
                best_subspace_dimension = subspace_dimension
                best_S_out = S_out
                best_amplitudes = eigvecs

        total_energy = best_energy
        current_occupancies = best_occupancies
        carryover_full_strs = best_carryover
        subspace_dimension = best_subspace_dimension
        print(f"  Best of {num_batches} batches this iteration: {total_energy}")
        iteration_energies.append(total_energy)
        iteration_subspace_dims.append(subspace_dimension)

        if ni == max_iterations - 1:
            # Only the final iteration's winning batch is kept (matches final_energy/
            # final_subspace_dimension below) -- avoids holding every iteration's subspace in memory.
            n_kept = best_S_out.size()
            alpha_strs = np.empty(n_kept, dtype=np.int64)
            beta_strs = np.empty(n_kept, dtype=np.int64)
            for kk in range(n_kept):
                bs = best_S_out.get_n_th_bitstring(kk)
                alpha_strs[kk] = int(bs[norb:], 2)
                beta_strs[kk] = int(bs[:norb], 2)
            final_ci_state = FulqrumCIState(
                alpha_strs=alpha_strs, beta_strs=beta_strs,
                amplitudes=np.asarray(best_amplitudes).reshape(-1),
                norb=norb, nelec=(num_elec_a, num_elec_b),
            )

        iter_end = time.perf_counter()
        print(f"Iter {ni} took: {iter_end - iter_start:.4f} seconds\n")

    # final: last iteration's best-of-batches (unchanged behavior from before this history
    # tracking was added). min: best seen across every iteration, matching the cross-iteration
    # `best_result` tracking in qiskit_addon_sqd's own reference diagonalize_fermionic_hamiltonian
    # -- our per-iteration best-of-batches selection alone (the e6d88a0d fix) only matches half of
    # that reference behavior; this closes the other half.
    final_energy = iteration_energies[-1]
    final_subspace_dimension = iteration_subspace_dims[-1]
    min_idx = int(np.argmin(iteration_energies))
    min_energy = iteration_energies[min_idx]
    min_subspace_dimension = iteration_subspace_dims[min_idx]
    max_subspace_dimension = max(iteration_subspace_dims)
    mean_energy = float(np.mean(iteration_energies))
    std_energy = float(np.std(iteration_energies))
    print(f"Final energy (last iteration): {final_energy}")
    print(f"Min energy (best of all {max_iterations} iterations): {min_energy}")
    print(f"Mean energy across iterations: {mean_energy} +/- {std_energy}")
    print(f"Largest subspace dimension explored: {max_subspace_dimension}")

    return SQDEnergyResult(
        final_energy=final_energy, min_energy=min_energy, mean_energy=mean_energy, std_energy=std_energy,
        final_subspace_dimension=final_subspace_dimension, min_subspace_dimension=min_subspace_dimension,
        max_subspace_dimension=max_subspace_dimension, final_ci_state=final_ci_state,
    )
