#!/bin/bash
echo "Method,Energy" > energies.csv
psi4 -i n2psi.in -o n2psi.out
rhf_energy=$(grep -i '@RHF Final Energy:' n2psi.out | awk '{print $NF}' | tail -n 1) 
casscf_energy=$(grep -i "@MCSCF Final Energy:" n2psi.out | awk '{print $NF}') 
fci_energy=$(grep -i "FCI Root 0 energy =" n2psi.out | awk '{print $NF}')

echo "HF,${rhf_energy}" >> energies.csv
echo "CASSCF,${casscf_energy}" >> energies.csv
echo "FCI,${fci_energy}" >> energies.csv

v2rdm_energy=$(grep -i "v2RDM total energy:" n2psi.out | awk '{print $NF}') 

echo "dqg,${v2rdm_energy}" >> energies.csv
