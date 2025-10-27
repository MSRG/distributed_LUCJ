import pyscf
mol = pyscf.gto.Mole()
mol.build(
    atom="molecules/n_acenes/decacene.xyz",
    basis="STO-3G",
    symmetry="D2h",
    spin=0,
    charge=0
)

scf = pyscf.scf.UHF(mol).run()


print(mol.nao_nr())
print(scf.mo_occ)
