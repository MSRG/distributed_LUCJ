"""Generate a null-model counts.npz for the random-bitstring control Arno asked for (K-trend and
shot-regression questions): bitstrings with the correct per-spin-sector electron count (so they
pass the same postselection real hardware samples do) but otherwise uniformly random, via
qiskit_addon_sqd.counts.generate_counts_bipartite_hamming -- no hand-rolled sampling.

Matches a real run's counts.npz on n_qubits; n_shots and the electron counts (hamming_left/right)
must be supplied explicitly: the real counts.npz stores signed quasi-probabilities (post twirling/
error mitigation), not raw per-shot frequencies, so there is nothing in the file itself to infer
the declared evaluation count or electron numbers from.

    python make_random_control_counts.py <real_counts.npz> <n_shots> --nelec-a N --nelec-b N [--seed N]
"""
import argparse
import numpy as np
from qiskit_addon_sqd.counts import generate_counts_bipartite_hamming, counts_to_arrays

parser = argparse.ArgumentParser()
parser.add_argument('real_counts_npz')
parser.add_argument('n_shots', type=int)
parser.add_argument('--nelec-a', type=int, required=True, help='alpha-spin electron count (hamming_right)')
parser.add_argument('--nelec-b', type=int, required=True, help='beta-spin electron count (hamming_left)')
parser.add_argument('--seed', type=int, default=0)
parser.add_argument('--out', default=None)
args = parser.parse_args()

real = np.load(args.real_counts_npz, allow_pickle=True)
n_qubits = real['bitstring_matrix_full'].shape[1]

counts = generate_counts_bipartite_hamming(
    args.n_shots, n_qubits, hamming_right=args.nelec_a, hamming_left=args.nelec_b, rand_seed=args.seed
)
bitstring_matrix_full, probs_arr_full = counts_to_arrays(counts)

out = args.out or args.real_counts_npz.replace('_counts.npz', '_RANDOM_counts.npz')
assert out != args.real_counts_npz, 'refusing to overwrite the real counts file'
np.savez(out, bitstring_matrix_full=bitstring_matrix_full, probs_arr_full=probs_arr_full)
print(f'{out}: {bitstring_matrix_full.shape[0]} unique bitstrings from {args.n_shots} random shots '
      f'(hamming_right={args.nelec_a}, hamming_left={args.nelec_b}), {n_qubits} qubits '
      f'(source: {args.real_counts_npz})')
