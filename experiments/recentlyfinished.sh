#!/bin/bash
cat ../classical_data/hchains/*/H26/Energy.csv  | grep -iw  SCI | sort
cat H26/STO-3G/L1/H26_STO-3G_L1_real_ibm_quebec_LUCJ_energy_2000spb_10maxiter_5batches.txt
cat H26/STO-3G/L1/H26_STO-3G_L1_real_ibm_quebec_dLUCJ_energy_2000spb_10maxiter_5batches.txt
cat H26/cc-pVDZ/L1/H26_cc-pVDZ_L1_real_ibm_quebec_LUCJ_energy_2000spb_10maxiter_5batches.txt
cat H26/cc-pVDZ/L1/H26_cc-pVDZ_L1_real_ibm_quebec_dLUCJ_energy_2000spb_10maxiter_5batches.txt
cat H26/cc-pVTZ/L1/H26_cc-pVTZ_L1_real_ibm_quebec_LUCJ_energy_2000spb_10maxiter_5batches.txt
cat H26/cc-pVTZ/L1/H26_cc-pVTZ_L1_real_ibm_quebec_dLUCJ_energy_2000spb_10maxiter_5batches.txt
