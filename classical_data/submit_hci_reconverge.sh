#!/bin/bash
# Submit HCI cutoff reruns (1e-5, 1e-6) only for cases where the default-cutoff (5e-4) HCI energy
# is >= 1 mEh from the DMRG/CASCI reference. Skips H2/H10 (already < 0.5 mEh, no rerun needed).
#
# Generated from classical_data/hchains/energies.xlsx and classical_data/nacenes/energies.xlsx; gaps in mEh:
#   H18    STO-3G  7.66   cc-pVDZ  3.76   cc-pVTZ  1.89
#   H26    STO-3G 22.58   cc-pVDZ 10.55   cc-pVTZ  5.90
#   H34    STO-3G 40.12   cc-pVDZ 19.18   cc-pVTZ 12.47
#   H42    STO-3G 56.70   cc-pVDZ 29.84   cc-pVTZ 20.62
#   H50    STO-3G 70.69   cc-pVDZ 44.48   cc-pVTZ 30.81
#   undecacene    STO-3G 85.39
#   dodecacene    STO-3G 92.88
#   icosacene     STO-3G -41.29   (HCI already below DMRG; included since |gap| >= 1 mEh)
#   henicosacene  STO-3G 102.55
#
#   bash submit_hci_reconverge.sh     # run from classical_data/, on Nibi
top=$(pwd)
for case in \
  "hchains/STO-3G/H18" "hchains/cc-pVDZ/H18" "hchains/cc-pVTZ/H18" \
  "hchains/STO-3G/H26" "hchains/cc-pVDZ/H26" "hchains/cc-pVTZ/H26" \
  "hchains/STO-3G/H34" "hchains/cc-pVDZ/H34" "hchains/cc-pVTZ/H34" \
  "hchains/STO-3G/H42" "hchains/cc-pVDZ/H42" "hchains/cc-pVTZ/H42" \
  "hchains/STO-3G/H50" "hchains/cc-pVDZ/H50" "hchains/cc-pVTZ/H50" \
  "nacenes/STO-3G/undecacene" "nacenes/STO-3G/dodecacene" \
  "nacenes/STO-3G/icosacene" "nacenes/STO-3G/henicosacene"; do
  for cutoff in "1e-05" "1e-06"; do
    cd "$top/$case" && sbatch "run_hci_${cutoff}.sh"
  done
done
cd "$top"
