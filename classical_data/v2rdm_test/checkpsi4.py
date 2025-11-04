import psi4

# Set memory and output file
psi4.set_memory("10 GB")
psi4.core.set_output_file("N2_CASSCF_FCI.out", True)

# Define the N2 molecule (bond length ~1.098 Å is roughly experimental)
n2 = psi4.geometry("""
N
N 1 1.098
""")

# Global options: use the 6-31G basis set and density fitting for SCF.
psi4.set_options({
    "basis": "STO-3G",
    "scf_type": "df",
})

# Perform the Hartree-Fock (HF) calculation
hf_energy, hf_wfn = psi4.energy("scf", return_wfn=True)
print("HF Energy: {:.6f} a.u.".format(hf_energy))

# --- CASSCF Calculation (CAS(6,6)) ---
# For a CAS(6,6) in Psi4, we specify the number of active electrons and orbitals.
# Many Psi4 examples use the following keywords:
psi4.set_options({
    'mcscf__restricted_docc':[ 2, 0, 0, 0, 0, 2, 0, 0 ],
    'mcscf__active':[ 1, 0, 1, 1, 0, 1, 1, 1 ],
    "mcscf__maxiter": 100,  # Increase iterations if necessary
})
# Run the CASSCF calculation (which internally uses a multi-configurational SCF)
casscf_energy, casscf_wfn = psi4.energy("casscf", ref_wfn=hf_wfn, return_wfn=True)
print("CASSCF Energy: {:.6f} a.u.".format(casscf_energy))

# --- FCI Calculation ---
# Now we use the DETCI module to perform a full CI calculation within the active space.
# We need to specify how the orbitals are partitioned.
# In this example, we assume that the active space consists of 6 orbitals.
#
# The set_local_option calls for 'detci' are used to tell Psi4 which orbitals to treat as active.
# Here we pass lists of length 6 for both "restricted_docc" (orbitals that are doubly occupied
# outside the CAS) and "active" (orbitals in the CAS). For a pure CAS calculation with 6 electrons
# in 6 orbitals, the active list is all ones and there are no remaining restricted orbitals in the CAS space.
psi4.core.set_local_option("detci", "restricted_docc", [ 0, 0, 0, 0, 0, 0, 0, 0 ])
psi4.core.set_local_option("detci", "active", [ 3, 0, 1, 1, 0, 3, 1, 1 ])
psi4.core.set_local_option("detci", "fci", True)

# Perform the FCI calculation using the wavefunction obtained from the CASSCF calculation.
# (In many workflows you can use the CASSCF wavefunction as the reference.)
fci_energy = psi4.energy("fci", ref_wfn=casscf_wfn, return_wfn=False)
print("FCI Energy: {:.6f} a.u.".format(fci_energy))

