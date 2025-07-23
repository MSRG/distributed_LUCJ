#!/bin/bash
echo "Method,Energy" > energies.csv
psi4 -i Hn_input.dat -o Hn_output.dat
rhf_energy=$(grep -i '@RHF Final Energy:' Hn_output.dat | awk '{print $NF}' | tail -n 1) 
casscf_energy=$(grep -i "@MCSCF Final Energy:" Hn_output.dat | awk '{print $NF}') 
fci_energy=$(grep -i "FCI Root 0 energy =" Hn_output.dat | awk '{print $NF}')

echo "HF,${rhf_energy}" >> energies.csv
echo "CASSCF,${casscf_energy}" >> energies.csv
echo "FCI,${fci_energy}" >> energies.csv

for i in Hn_*_input.dat; do
    base="${i%_input.dat}"
    echo "$base"
    psi4 -i $i -o "${base}_output.dat"
		v2rdm_energy=$(grep -i "v2RDM total energy:" ${base}_output.dat | awk '{print $NF}') 

		echo "${base},${v2rdm_energy}" >> energies.csv
done
