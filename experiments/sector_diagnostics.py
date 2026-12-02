"""Raw-sample diagnostics split by spin sector (Arno, 2026-11-27, point 1c): valid fraction and mean excitation level of
the alpha and the beta strings separately, for LUCJ and dLUCJ on ibm_pittsburgh with 8x10^4 evaluations.

Both methods are counted per measured shot, without weights, so the numbers describe what each sector's circuit
actually produced on the device:
  LUCJ   the alpha (beta) half of every shot of the monolithic circuit, from *_counts.npz (columns n: are alpha,
         columns :n beta, the qiskit-addon-sqd convention; probabilities times the shot count give shots).
  dLUCJ  every shot of the alpha (beta) half-circuit over all QPD subexperiments, from the raw IBM registers
         (~/dLUCJ_qpd_raw/<run>_qpdraw.npz, label 0 = alpha job, label 1 = beta job). The QPD signs and coefficients
         are not applied: they weight strings in the recombined distribution but do not change which strings a
         half-circuit measured.
A string is valid if its Hamming weight equals the number of electrons of its sector (N_MO/2, closed shells). The
excitation level of a valid string is the number of its electrons outside the HF occupied orbitals. Which end of the
string holds the HF orbitals is taken, per run, as the end that gives the lower mean excitation (as counts_diagnostics.py
does), and the same end is used for both sectors.

DATA points at the checkout that holds the run files (they are not all in git).
Writes manuscript_data/sector_diagnostics.csv.
"""
import os, re, glob
from math import comb
import numpy as np
import pandas as pd
from qiskit.primitives import BitArray

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get('DATA', HERE)
RAW = os.path.expanduser('~/dLUCJ_qpd_raw')
SYSTEMS = [(f'H{n}', b) for n in (10, 18, 26, 34) for b in ('STO-3G', 'cc-pVDZ', 'cc-pVTZ')]


def norb_nelec(d):
    for f in glob.glob(f'{d}/*FCIDUMP'):
        m = re.search(r'NORB=\s*(\d+),\s*NELEC=\s*(\d+)', open(f).read(400))
        if m:
            return int(m.group(1)), int(m.group(2))
    raise RuntimeError(f'no FCIDUMP in {d}')


def stats(H, w, k, lo):
    """H: (rows, n) bool half-strings, w: shots per row. Valid fraction, mean excitation and its standard error."""
    n = H.shape[1]
    valid = H.sum(1) == k
    occ = H[:, :k] if lo else H[:, n - k:]
    ex = k - occ.sum(1)
    wv, ev = w[valid], ex[valid]
    mean = float((wv * ev).sum() / wv.sum())
    var = float((wv * (ev - mean) ** 2).sum() / wv.sum())
    return dict(valid_pct=100 * wv.sum() / w.sum(), mean_exc=mean, mean_exc_se=np.sqrt(var / wv.sum()), shots=int(w.sum()))


def lucj_halves(f, shots):
    z = np.load(f)
    M, p = z['bitstring_matrix_full'].astype(bool), z['probs_arr_full'].astype(float)
    n = M.shape[1] // 2
    w = p / p.sum() * shots
    return M[:, n:], M[:, :n], w, w                  # alpha, beta


def dlucj_halves(name):
    raw = np.load(f'{RAW}/{name}_qpdraw.npz')
    out = []
    for lab in (0, 1):
        keys = sorted({k.rsplit('_observable_measurements', 1)[0] for k in raw.files
                       if k.startswith(f'{lab}_') and k.endswith('_observable_measurements')})
        mats = [BitArray(raw[k + '_observable_measurements'], int(raw[k + '_observable_measurements_nbits'])) for k in keys]
        ba = BitArray.concatenate_shots(mats)
        out.append(ba)
    A, B = (np.array([[c == '1' for c in s] for s in ba.get_bitstrings()], dtype=bool) for ba in out)
    return A, B, np.ones(len(A)), np.ones(len(B))


def main():
    rows = []
    for name, basis in SYSTEMS:
        d = f'{DATA}/{name}/{basis}/L1'
        n, ne = norb_nelec(d)
        k = ne // 2
        for method in ('LUCJ', 'dLUCJ'):
            stem = f'80000_{name}_{basis}_L1_real_ibm_pittsburgh_{method}'
            if method == 'LUCJ':
                f = f'{d}/{stem}_counts.npz'
                if not os.path.exists(f):
                    continue
                A, B, wa, wb = lucj_halves(f, 80000)
            else:
                if not os.path.exists(f'{RAW}/{stem}_qpdraw.npz'):
                    continue
                A, B, wa, wb = dlucj_halves(stem)
            assert A.shape[1] == n and B.shape[1] == n, (stem, A.shape, n)
            lo = min((True, False), key=lambda o: stats(A, wa, k, o)['mean_exc'] + stats(B, wb, k, o)['mean_exc'])
            sa, sb = stats(A, wa, k, lo), stats(B, wb, k, lo)
            rows.append(dict(name=name, basis=basis, method=method, norb=n, k=k,
                             valid_random_pct=100 * comb(n, k) / 2 ** n, mean_exc_random=k * (n - k) / n,
                             **{f'alpha_{x}': v for x, v in sa.items()}, **{f'beta_{x}': v for x, v in sb.items()}))
            r = rows[-1]
            print(f"{name:4s} {basis:8s} {method:6s} valid a/b {r['alpha_valid_pct']:6.2f}/{r['beta_valid_pct']:6.2f} "
                  f"(rand {r['valid_random_pct']:.2f})  <l> a/b {r['alpha_mean_exc']:.3f}({r['alpha_mean_exc_se']:.3f})/"
                  f"{r['beta_mean_exc']:.3f}({r['beta_mean_exc_se']:.3f}) (rand {r['mean_exc_random']:.2f})  shots a/b {r['alpha_shots']}/{r['beta_shots']}")
    pd.DataFrame(rows).to_csv(f'{HERE}/manuscript_data/sector_diagnostics.csv', index=False)
    print('wrote', len(rows))


def write_table(out=None):
    """SI table tab:sector_diag from manuscript_data/sector_diagnostics.csv: systems with both methods on ibm_pittsburgh."""
    out = out or f'{HERE}/manuscript_tables'
    os.makedirs(out, exist_ok=True)
    df = pd.read_csv(f'{HERE}/manuscript_data/sector_diagnostics.csv')
    both = df.groupby(['name', 'basis']).method.nunique()
    df = df[[both[(r['name'], r['basis'])] == 2 for _, r in df.iterrows()]]
    se = lambda m, s: f'{m:.3f}({round(s * 1000):d})'
    L = [r'\begin{table}[ht]', r'\centering',
         r'\caption{\textbf{Raw-count diagnostics by spin sector.}',
         r'Valid: fraction of the measured $\alpha$ ($\beta$) strings with the correct number of electrons in that sector; Random: the same '
         r'for uniformly random strings; $\langle \ell\rangle$: mean excitation level of the valid $\alpha$ ($\beta$) strings, with the standard '
         r'error in units of the last digit in parentheses, against the value for uniformly random strings.',
         r'All runs used $8\times10^{4}$ evaluations on \texttt{ibm\_pittsburgh}.',
         r'Both methods are counted per measured shot and without weights: for LUCJ, the $\alpha$ and $\beta$ halves of every shot of the '
         r'monolithic circuit, and for dLUCJ, every shot of the $\alpha$ and of the $\beta$ half-circuit over all QPD subexperiments '
         r'($\kappa^{2}$ times as many shots), from the raw registers returned by the device, so the quasi-probability signs and coefficients, '
         r'which weight the strings only after recombination, do not enter.}',
         r'\label{tab:sector_diag}', r'\small', r'\setlength{\tabcolsep}{3pt}', r'\begin{tabular}{lllrrrrrr}', r'\toprule',
         r'System & Basis & Method & Valid$_{\alpha}$ (\%) & Valid$_{\beta}$ (\%) & Random (\%) & $\langle \ell\rangle_{\alpha}$ & '
         r'$\langle \ell\rangle_{\beta}$ & $\langle \ell\rangle_{\mathrm{rand}}$ \\', r'\midrule']
    order = {'STO-3G': 0, 'cc-pVDZ': 1, 'cc-pVTZ': 2}
    df = df.assign(n=df.name.str[1:].astype(int), b=df.basis.map(order), m=(df.method == 'dLUCJ').astype(int))
    for _, r in df.sort_values(['n', 'b', 'm']).iterrows():
        L.append(f"H$_{{{r['n']}}}$ & {r['basis']} & {r['method']} & {r['alpha_valid_pct']:.2f} & {r['beta_valid_pct']:.2f} & "
                 f"{r['valid_random_pct']:.2f} & {se(r['alpha_mean_exc'], r['alpha_mean_exc_se'])} & "
                 f"{se(r['beta_mean_exc'], r['beta_mean_exc_se'])} & {r['mean_exc_random']:.2f} \\\\")
    L += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
    open(f'{out}/tab_sector_diag.tex', 'w').write('\n'.join(L) + '\n')
    return len(df)


if __name__ == '__main__':
    main()
    print('table rows:', write_table())
