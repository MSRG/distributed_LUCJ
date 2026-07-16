"""Sample-based quantum diagonalization (SQD) with two interchangeable backends.

This module exposes two functions that mirror the interface of the Qiskit SQD
addon's :func:`qiskit_addon_sqd.fermion.diagonalize_fermionic_hamiltonian`:

* :func:`diagonalize_fermionic_hamiltonian_trim` -- diagonalizes each batch with
  the ``trimci`` trim-CI engine (the ``sqd_trim.py`` workflow).
* :func:`diagonalize_fermionic_hamiltonian_fulqrum` -- diagonalizes each batch
  with ``fulqrum`` RAMPS subspace trimming followed by a PRIMME eigensolve (the
  ``n2_ramps.py`` workflow).

Both share the addon's self-consistent driver loop
(:func:`_run_sqd_loop`): post-selection / configuration recovery, subsampling
into ``num_batches`` batches of ``samples_per_batch`` shots, per-batch
diagonalization, lowest-energy batch selection, high-weight carryover, and
convergence checking. They differ only in the per-batch diagonalizer, and both
return the same :class:`SelectedCIResult` / :class:`SelectedCIState` objects.

Note: the heavy dependencies (``qiskit_addon_sqd``, ``fulqrum``, ``trimci``,
``primme``) are imported lazily inside the backend that needs them, so importing
this module -- and using one backend -- does not require the other backend's
dependencies to be installed.
"""

from __future__ import annotations

import logging
import math
import timeit
from dataclasses import dataclass
from typing import Callable, cast

import numpy as np

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Result dataclasses (mirror the addon's SCIState / SCIResult; carried over
# from sqd_trim.py so both backends return a common type).
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class SelectedCIState:
    """A selected configuration interaction state vector."""

    determinants: list[tuple[int, int]]
    """The determinants in the state vector, as ``(alpha, beta)`` integer pairs."""

    coeffs: np.ndarray
    """The coefficients of the determinants."""

    norb: int
    """The number of spatial orbitals."""

    nelec: tuple[int, int]
    """The numbers of alpha and beta electrons."""

    def orbital_occupancies(self) -> tuple[np.ndarray, np.ndarray]:
        """Average orbital occupancies."""
        occs_a = [0.0] * self.norb
        occs_b = [0.0] * self.norb
        for (det_a, det_b), coeff in zip(self.determinants, self.coeffs):
            prob = abs(coeff) ** 2
            for orb in range(det_a.bit_length()):
                occs_a[orb] += (det_a >> orb & 1) * prob
            for orb in range(det_b.bit_length()):
                occs_b[orb] += (det_b >> orb & 1) * prob
        return np.array(occs_a), np.array(occs_b)

    def save(self, filename):
        """Save the SCIState object to an .npz file."""
        np.savez(
            filename,
            determinants=self.determinants,
            coeffs=self.coeffs,
            norb=self.norb,
            nelec=self.nelec,
        )

    @classmethod
    def load(cls, filename):
        """Load an SCIState object from an .npz file."""
        with np.load(filename) as data:
            return cls(
                determinants=[(int(a), int(b)) for a, b in data["determinants"]],
                coeffs=data["coeffs"],
                norb=int(data["norb"]),
                nelec=(int(data["nelec"][0]), int(data["nelec"][1])),
            )


@dataclass(frozen=True)
class SelectedCIResult:
    """Result of an SCI calculation."""

    energy: float
    """The SCI (electronic) energy. Nuclear repulsion is the caller's responsibility."""

    sci_state: SelectedCIState
    """The SCI state."""

    orbital_occupancies: tuple[np.ndarray, np.ndarray]
    """The average orbital occupancies."""

    rdm1: np.ndarray | None = None
    """Spin-summed 1-particle reduced density matrix."""

    rdm2: np.ndarray | None = None
    """Spin-summed 2-particle reduced density matrix."""


# A per-batch diagonalizer: given the alpha/beta CI-string lists whose Cartesian
# product defines a subspace, return the SCI result for that subspace.
DiagonalizeSubspace = Callable[[np.ndarray, np.ndarray], SelectedCIResult]


# ---------------------------------------------------------------------------
# Small helpers shared by the driver loop.
# ---------------------------------------------------------------------------


def _normalize_max_dim(
    max_dim: int | tuple[int, int] | None,
) -> tuple[int | None, int | None]:
    """Normalize ``max_dim`` to a ``(max_dim_a, max_dim_b)`` pair.

    ``None`` means "keep every sampled string" in that sector.
    """
    if max_dim is None:
        return None, None
    if isinstance(max_dim, tuple):
        return max_dim
    return max_dim, max_dim


def _normalize_include(
    include_configurations: list[int] | tuple[list[int], list[int]] | np.ndarray | None,
) -> tuple[np.ndarray, np.ndarray]:
    """Normalize ``include_configurations`` to ``(include_a, include_b)`` int arrays.

    Following the addon's semantics, these are separate alpha/beta CI-string
    lists (*not* determinant pairs). A single list/array is used for both
    sectors.
    """
    if include_configurations is None:
        empty = np.array([], dtype=np.int64)
        return empty, empty
    if isinstance(include_configurations, tuple):
        include_a, include_b = include_configurations
        return np.asarray(include_a, dtype=np.int64), np.asarray(
            include_b, dtype=np.int64
        )
    arr = np.asarray(include_configurations, dtype=np.int64)
    return arr, arr


def _unique_with_order_preserved(values: np.ndarray) -> np.ndarray:
    """Return the unique entries of ``values``, preserving first-seen order."""
    values = np.asarray(values)
    if values.size == 0:
        return values
    _, idx = np.unique(values, return_index=True)
    return values[np.sort(idx)]


def _ordered_by_count(strings: np.ndarray, counts: np.ndarray) -> np.ndarray:
    """Sort ``strings`` by descending ``counts`` (most-sampled first)."""
    order = np.argsort(counts)[::-1]
    return strings[order]


def _build_sector_strings(
    sampled: np.ndarray,
    include: np.ndarray,
    carryover: np.ndarray,
    max_dim: int | None,
) -> np.ndarray:
    """Assemble one spin sector's CI strings for a batch.

    Concatenate included + carried-over + count-ordered sampled strings,
    deduplicate (order preserved so high-priority strings survive truncation),
    truncate to ``max_dim``, then sort (the solvers expect sorted strings).
    """
    combined = np.concatenate(
        (
            np.asarray(include, dtype=np.int64),
            np.asarray(carryover, dtype=np.int64),
            np.asarray(sampled, dtype=np.int64),
        )
    )
    combined = _unique_with_order_preserved(combined)
    if max_dim is not None:
        combined = combined[:max_dim]
    combined.sort()
    return combined


# ---------------------------------------------------------------------------
# Shared driver loop (the addon's diagonalize_fermionic_hamiltonian workflow).
# ---------------------------------------------------------------------------


def _run_sqd_loop(
    bit_array,
    samples_per_batch: int,
    norb: int,
    nelec: tuple[int, int],
    diagonalize_subspace: DiagonalizeSubspace,
    *,
    num_batches: int = 1,
    energy_tol: float = 1e-8,
    occupancies_tol: float = 1e-5,
    max_iterations: int = 100,
    symmetrize_spin: bool = False,
    max_dim: int | tuple[int, int] | None = None,
    include_configurations=None,
    initial_occupancies: tuple[np.ndarray, np.ndarray] | None = None,
    carryover_threshold: float = 1e-4,
    callback: Callable[[list[SelectedCIResult]], None] | None = None,
    seed=None,
) -> SelectedCIResult:
    """Run the SQD self-consistent loop, delegating diagonalization to a backend.

    This reproduces the structure of the Qiskit addon's
    ``diagonalize_fermionic_hamiltonian`` but with a pluggable per-batch
    diagonalizer (``diagonalize_subspace``). See the module docstring.
    """
    # Imported here so the addon's sampling utilities are only required when a
    # backend is actually invoked.
    from qiskit_addon_sqd.configuration_recovery import recover_configurations
    from qiskit_addon_sqd.counts import (
        bit_array_to_arrays,
        bitstring_matrix_to_integers,
    )
    from qiskit_addon_sqd.subsampling import (
        postselect_by_hamming_right_and_left,
        subsample,
    )

    if max_iterations < 1:
        raise ValueError("Maximum number of iterations must be at least 1.")

    rng = np.random.default_rng(seed)
    n_alpha, n_beta = nelec
    max_dim_a, max_dim_b = _normalize_max_dim(max_dim)
    include_a, include_b = _normalize_include(include_configurations)

    # Accept either a qiskit ``BitArray`` (raw shots) or a precomputed
    # ``(bitstring_matrix, probabilities)`` tuple. The tuple form lets callers
    # pass quasiprobability distributions (e.g. circuit-cut / distributed-LUCJ
    # reconstructions) that a BitArray -- which only stores non-negative integer
    # shot counts -- cannot represent. Probabilities must already be a valid
    # non-negative distribution that sums to 1 (clip/renormalize beforehand).
    if isinstance(bit_array, tuple):
        raw_bitstrings, raw_probs = bit_array
        raw_bitstrings = np.ascontiguousarray(raw_bitstrings, dtype=bool)
        raw_probs = np.ascontiguousarray(raw_probs, dtype=float)
    else:
        raw_bitstrings, raw_probs = bit_array_to_arrays(bit_array)

    current_occupancies = initial_occupancies
    current_energy = float("inf")
    current_result: SelectedCIResult | None = None
    carryover_a = np.array([], dtype=np.int64)
    carryover_b = np.array([], dtype=np.int64)

    for iteration in range(max_iterations):
        if current_occupancies is None:
            # Without occupancy information, simply post-select bitstrings with
            # the correct numbers of spin-up and spin-down electrons.
            logger.info("Postselecting samples...")
            bitstrings, probs = postselect_by_hamming_right_and_left(
                raw_bitstrings, raw_probs, hamming_right=n_alpha, hamming_left=n_beta
            )
            if not bitstrings.size:
                raise ValueError(
                    "The input bit array did not contain any valid bitstrings. "
                    "Either pass a bit array that contains at least one valid "
                    "bitstring (with the correct right and left Hamming weights), "
                    "or specify a value for initial_occupancies."
                )
        else:
            # With occupancy information, refine the noisy configurations.
            logger.info("Performing configuration recovery...")
            t0 = timeit.default_timer()
            bitstrings, probs = recover_configurations(
                raw_bitstrings,
                raw_probs,
                current_occupancies,
                n_alpha,
                n_beta,
                rand_seed=rng,
            )
            logger.info(
                "Completed configuration recovery in %s seconds.",
                timeit.default_timer() - t0,
            )

        # Subsample into num_batches batches of samples_per_batch shots each.
        logger.info("Subsampling into %d batch(es)...", num_batches)
        batches = subsample(
            bitstrings,
            probs,
            samples_per_batch=samples_per_batch,
            num_batches=num_batches,
            rand_seed=rng,
        )

        # Convert each batch into a (strs_a, strs_b) pair whose Cartesian
        # product defines that batch's diagonalization subspace.
        ci_strings: list[tuple[np.ndarray, np.ndarray]] = []
        for samples in batches:
            # alpha = right half (columns norb:), beta = left half (columns :norb)
            samples_a, counts_a = np.unique(
                bitstring_matrix_to_integers(samples[:, norb:]), return_counts=True
            )
            samples_b, counts_b = np.unique(
                bitstring_matrix_to_integers(samples[:, :norb]), return_counts=True
            )
            sampled_a = _ordered_by_count(samples_a, counts_a)
            sampled_b = _ordered_by_count(samples_b, counts_b)

            if symmetrize_spin:
                # Share a single string list across both spin sectors.
                merged_sampled = _unique_with_order_preserved(
                    np.concatenate((sampled_a, sampled_b))
                )
                merged_include = np.concatenate((include_a, include_b))
                merged_carryover = np.concatenate((carryover_a, carryover_b))
                merged_max = None if max_dim_a is None else max(max_dim_a, max_dim_b or 0)
                strs = _build_sector_strings(
                    merged_sampled, merged_include, merged_carryover, merged_max
                )
                ci_strings.append((strs, strs))
            else:
                strs_a = _build_sector_strings(
                    sampled_a, include_a, carryover_a, max_dim_a
                )
                strs_b = _build_sector_strings(
                    sampled_b, include_b, carryover_b, max_dim_b
                )
                ci_strings.append((strs_a, strs_b))

        # Diagonalize every batch and keep the lowest-energy result.
        logger.info("Diagonalizing %d batch(es)...", len(ci_strings))
        t0 = timeit.default_timer()
        results = [diagonalize_subspace(sa, sb) for sa, sb in ci_strings]
        logger.info(
            "Completed batch diagonalization in %s seconds.",
            timeit.default_timer() - t0,
        )
        best_result = min(results, key=lambda r: r.energy)

        if callback is not None:
            callback(results)

        # Convergence: energy and occupancies both stable.
        if (
            current_occupancies is not None
            and abs(best_result.energy - current_energy) < energy_tol
            and np.linalg.norm(
                np.ravel(best_result.orbital_occupancies)
                - np.ravel(current_occupancies),
                ord=np.inf,
            )
            < occupancies_tol
        ):
            current_result = best_result
            break

        # Update stored values for the next iteration.
        current_energy = best_result.energy
        current_occupancies = best_result.orbital_occupancies
        current_result = best_result

        # Carry over determinants with large CI weight into the next iteration.
        carryover_a, carryover_b = _compute_carryover(
            best_result.sci_state, carryover_threshold, symmetrize_spin
        )

    return cast(SelectedCIResult, current_result)


def _compute_carryover(
    sci_state: SelectedCIState,
    carryover_threshold: float,
    symmetrize_spin: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """Collect alpha/beta strings of determinants whose ``|coeff| > threshold``."""
    coeffs = np.abs(np.asarray(sci_state.coeffs))
    keep = coeffs > carryover_threshold
    dets_a: list[int] = []
    dets_b: list[int] = []
    for (det_a, det_b), keep_it in zip(sci_state.determinants, keep):
        if not keep_it:
            continue
        dets_a.append(det_a)
        dets_b.append(det_b)
        if symmetrize_spin and det_a != det_b:
            dets_a.append(det_b)
            dets_b.append(det_a)
    return (
        np.array(dets_a, dtype=np.int64),
        np.array(dets_b, dtype=np.int64),
    )


# ---------------------------------------------------------------------------
# Backend A: trimci trim-CI diagonalization (the sqd_trim.py workflow).
# ---------------------------------------------------------------------------


def diagonalize_fermionic_hamiltonian_trim(
    one_body_tensor: np.ndarray,
    two_body_tensor: np.ndarray,
    bit_array,
    samples_per_batch: int,
    norb: int,
    nelec: tuple[int, int],
    *,
    num_batches: int = 1,
    energy_tol: float = 1e-8,
    occupancies_tol: float = 1e-5,
    max_iterations: int = 100,
    symmetrize_spin: bool = False,
    max_dim: int | tuple[int, int] | None = None,
    include_configurations=None,
    initial_occupancies: tuple[np.ndarray, np.ndarray] | None = None,
    carryover_threshold: float = 1e-4,
    callback: Callable[[list[SelectedCIResult]], None] | None = None,
    seed=None,
    trim_factor: int = 10,
    verbose: bool = False,
) -> SelectedCIResult:
    """Run SQD using the ``trimci`` trim-CI engine to diagonalize each batch.

    Same interface as the Qiskit SQD addon's
    ``diagonalize_fermionic_hamiltonian``, with two backend-specific extras:

    * ``trim_factor`` -- the trim-CI recursion factor passed to ``trimci.trim``.
    * ``verbose`` -- forwarded to ``trimci.trim``.

    ``max_dim`` caps the number of alpha/beta strings per sector (as in the
    addon); ``trimci.trim`` then trims the resulting Cartesian-product pool down
    using the ``trim_factor`` schedule.
    """
    import trimci

    def diagonalize_subspace(
        strs_a: np.ndarray, strs_b: np.ndarray
    ) -> SelectedCIResult:
        # Build the Cartesian-product determinant pool for this subspace.
        pool = [
            trimci.create_determinant(int(a), int(b), norb)
            for a in strs_a
            for b in strs_b
        ]
        # Trim-diagonalize: keep ceil(|pool| / trim_factor) determinants.
        energy, trimmed_pool, coeffs = trimci.trim(
            pool,
            one_body_tensor,
            two_body_tensor,
            "",
            sum(nelec),
            norb,
            [trim_factor],
            [math.ceil(len(pool) / trim_factor)],
            verbosity=verbose,
        )
        sci_state = SelectedCIState(
            determinants=[(det.alpha, det.beta) for det in trimmed_pool],
            coeffs=np.asarray(coeffs),
            norb=norb,
            nelec=nelec,
        )
        return SelectedCIResult(
            energy=float(energy),
            sci_state=sci_state,
            orbital_occupancies=sci_state.orbital_occupancies(),
        )

    return _run_sqd_loop(
        bit_array,
        samples_per_batch,
        norb,
        nelec,
        diagonalize_subspace,
        num_batches=num_batches,
        energy_tol=energy_tol,
        occupancies_tol=occupancies_tol,
        max_iterations=max_iterations,
        symmetrize_spin=symmetrize_spin,
        max_dim=max_dim,
        include_configurations=include_configurations,
        initial_occupancies=initial_occupancies,
        carryover_threshold=carryover_threshold,
        callback=callback,
        seed=seed,
    )


# ---------------------------------------------------------------------------
# Backend B: fulqrum RAMPS + PRIMME diagonalization (the n2_ramps.py workflow).
# ---------------------------------------------------------------------------


def diagonalize_fermionic_hamiltonian_fulqrum(
    one_body_tensor: np.ndarray,
    two_body_tensor: np.ndarray,
    bit_array,
    samples_per_batch: int,
    norb: int,
    nelec: tuple[int, int],
    *,
    num_batches: int = 1,
    energy_tol: float = 1e-8,
    occupancies_tol: float = 1e-5,
    max_iterations: int = 100,
    symmetrize_spin: bool = False,
    max_dim: int | tuple[int, int] | None = None,
    include_configurations=None,
    initial_occupancies: tuple[np.ndarray, np.ndarray] | None = None,
    carryover_threshold: float = 1e-4,
    callback: Callable[[list[SelectedCIResult]], None] | None = None,
    seed=None,
    num_ramps_recursion: int = 3,
    ramps_trim_tol: float = 1e-14,
    residual_norm: float = 1e-3,
    primme_method: str = "PRIMME_LOBPCG_OrthoBasis",
    ramps_mode: str = "restricted",
) -> SelectedCIResult:
    """Run SQD using fulqrum RAMPS trimming + a PRIMME eigensolve per batch.

    Same interface as the Qiskit SQD addon's
    ``diagonalize_fermionic_hamiltonian``, with backend-specific extras:

    * ``num_ramps_recursion`` -- RAMPS recursion depth (heuristic; start at 2-3).
    * ``ramps_trim_tol`` -- RAMPS trimming tolerance.
    * ``residual_norm`` -- PRIMME residual-norm convergence threshold.
    * ``primme_method`` -- PRIMME eigensolver method.
    * ``ramps_mode`` -- which fulqrum RAMPS routine to use:

      - ``"restricted"`` (default) -- ``ramps_restricted_simple``: trim the
        Cartesian-product subspace *within* the sampled determinants. This is
        the standard SQD behavior -- the diagonalization subspace never leaves
        the set of configurations the sampler produced.
      - ``"open"`` -- ``ramps_open`` (added in fulqrum's ramps module): expand
        outward from the seed determinant through the Hamiltonian's
        connectivity, *not* restricted to the sampled subspace. This can
        discover determinants the sampler never returned, so the kept-subspace
        size is governed by ``num_ramps_recursion``/``ramps_trim_tol`` rather
        than by ``max_dim``/sampling. The JW-transformed Hamiltonian conserves
        both alpha and beta particle number, so the expansion stays in the
        correct ``nelec`` sector.

    ``max_dim`` caps the number of alpha/beta strings per sector, which bounds
    the Cartesian-product subspace handed to RAMPS (in ``"restricted"`` mode it
    bounds the trimming search; in ``"open"`` mode it only bounds the seed pool).
    """
    if ramps_mode not in ("restricted", "open"):
        raise ValueError(
            f"ramps_mode must be 'restricted' or 'open', got {ramps_mode!r}."
        )
    import fulqrum as fq
    import primme
    from fulqrum.convert.integrals import integrals_to_fq_fermionic_op
    from fulqrum.core import Subspace
    from fulqrum.ramps import ramps_restricted_simple
    from scipy.sparse.linalg import LinearOperator

    # ``ramps_open`` was added to fulqrum's ramps module more recently than
    # ``ramps_restricted_simple``; import it only when requested so this backend
    # still works (in "restricted" mode) against older fulqrum builds.
    if ramps_mode == "open":
        try:
            from fulqrum.ramps import ramps_open
        except ImportError as exc:  # pragma: no cover - depends on fulqrum build
            raise ImportError(
                "ramps_mode='open' requires fulqrum.ramps.ramps_open, which is "
                "not available in the installed fulqrum build. Update fulqrum "
                "(qiskit-community) or use ramps_mode='restricted'."
            ) from exc

    # Build the JW-transformed operator once -- it depends only on the integrals,
    # not on the per-batch subspace.
    fermionic_op = integrals_to_fq_fermionic_op(
        one_body_integrals=one_body_tensor, two_body_integrals=two_body_tensor
    )
    fulqrum_operator = fermionic_op.extended_jw_transformation()
    fulqrum_operator, constant_energy = fulqrum_operator.remove_constant_terms()
    logger.info("Built fulqrum operator; constant energy = %s", constant_energy)

    eps = np.finfo(np.float64).eps

    def diagonalize_subspace(
        strs_a: np.ndarray, strs_b: np.ndarray
    ) -> SelectedCIResult:
        # fulqrum half-string mode: each register is a list of width-norb binary
        # strings; fulqrum builds full strings as (beta + alpha) and takes their
        # Cartesian product. The addon's integer CI strings have bit j = orbital
        # j, so a zero-padded binary repr (MSB-first) is the matching format.
        alpha_strs = [format(int(a), f"0{norb}b") for a in strs_a]
        beta_strs = [format(int(b), f"0{norb}b") for b in strs_b]
        S = fq.Subspace([alpha_strs, beta_strs])

        # RAMPS needs a seed determinant and its energy; use the lowest-diagonal
        # determinant of the subspace (the HF state in the typical case).
        seed_diag = fq.SubspaceHamiltonian(fulqrum_operator, S).diagonal_vector()
        seed_idx = int(np.argmin(seed_diag))
        seed_bitstring = S.get_n_th_bitstring(seed_idx)
        target_subspace = Subspace([[seed_bitstring]])
        # fulqrum's ramps_open / ramps_restricted_simple require a
        # SubspaceHamiltonian (not a bare operator) as the "Hamiltonian"
        # argument -- reuse the seed-subspace wrapper for both the target
        # energy lookup and the RAMPS calls below.
        Hsub_seed = fq.SubspaceHamiltonian(fulqrum_operator, target_subspace)
        target_energy = Hsub_seed.diagonal_vector()[0]

        # RAMPS-refine the subspace. "restricted" trims within the sampled
        # subspace S; "open" expands freely from the seed (no S restriction).
        if ramps_mode == "open":
            S_out = ramps_open(
                Hsub_seed,
                target_subspace,
                target_energy,
                num_ramps_recursion,
                tol=ramps_trim_tol,
            )
        else:
            S_out = ramps_restricted_simple(
                Hsub_seed,
                target_subspace,
                target_energy,
                S,
                num_ramps_recursion,
                tol=ramps_trim_tol,
            )

        # Build the subspace Hamiltonian and a CSR LinearOperator for eigensolving.
        Hsub = fq.SubspaceHamiltonian(fulqrum_operator, S_out)
        Hsub_csr_linop = Hsub.to_csr_linearoperator_fast()

        # Initial guess: unit vector on the lowest-diagonal determinant.
        diag_vec = Hsub.diagonal_vector()
        n = len(S_out)
        v0 = np.zeros((n, 1), dtype=Hsub.dtype)
        v0[int(np.argmin(diag_vec))] = 1.0

        # Jacobi (diagonal) preconditioner.
        def apply_precond(x):
            if x.ndim == 1:
                return x / diag_vec
            shifts = primme.get_eigsh_param("ShiftsForPreconditioner")
            y = np.copy(x)
            for i in range(x.shape[1]):
                denom = diag_vec - shifts[i]
                denom = np.where(
                    np.abs(denom) < 1e-10, 1e-10 * np.sign(denom + eps), denom
                )
                y[:, i] = x[:, i] / denom
            return y

        OPinv = LinearOperator((n, n), matvec=apply_precond, dtype=float)

        def _conv(eval, evec, resNorm):
            return resNorm < residual_norm

        eigvals, eigvecs = primme.eigsh(
            Hsub_csr_linop,
            k=1,
            which="SA",
            v0=v0,
            method=primme_method,
            OPinv=OPinv,
            convtest=_conv,
        )

        # Restore the constant (identity) term removed earlier so the reported
        # electronic energy is comparable to the trim backend. Nuclear repulsion
        # remains the caller's responsibility (matches the addon).
        energy = float(eigvals[0]) + float(constant_energy)

        # Map each retained bitstring back to an (alpha, beta) determinant pair.
        # get_n_th_bitstring returns a (beta + alpha) string of length 2*norb.
        coeffs = np.asarray(eigvecs[:, 0])
        determinants: list[tuple[int, int]] = []
        for i in range(n):
            full = S_out.get_n_th_bitstring(i)
            beta = int(full[:norb], 2)
            alpha = int(full[norb:], 2)
            determinants.append((alpha, beta))

        sci_state = SelectedCIState(
            determinants=determinants,
            coeffs=coeffs,
            norb=norb,
            nelec=nelec,
        )
        return SelectedCIResult(
            energy=energy,
            sci_state=sci_state,
            orbital_occupancies=sci_state.orbital_occupancies(),
        )

    return _run_sqd_loop(
        bit_array,
        samples_per_batch,
        norb,
        nelec,
        diagonalize_subspace,
        num_batches=num_batches,
        energy_tol=energy_tol,
        occupancies_tol=occupancies_tol,
        max_iterations=max_iterations,
        symmetrize_spin=symmetrize_spin,
        max_dim=max_dim,
        include_configurations=include_configurations,
        initial_occupancies=initial_occupancies,
        carryover_threshold=carryover_threshold,
        callback=callback,
        seed=seed,
    )
