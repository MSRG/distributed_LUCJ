import numpy as np
import os
import shutil
import struct
import subprocess
import tempfile
from collections.abc import Sequence
from pathlib import Path
import pandas as pd
import pyscf
import math
from pyscf import gto, scf, mcscf, cc, tools, lib
from qiskit_addon_sqd.fermion import SCIResult, SCIState, bitstring_matrix_to_ci_strs
import ctypes
try:
    from pyscf.shciscf import shci
except ModuleNotFoundError as e:
    print(f'{e} not found using PySCF')

try:
    from qiskit_addon_dice_solver import solve_hci
except ModuleNotFoundError as e:
    print(f'{e} not found using PySCF')
    from qiskit_addon_sqd.fermion import solve_sci



def run_pyscf(StructurePath,
        BasisSet,
        ActiveSpace,
        Symmetry,
        Spin,
        Charge,
        NFroz,
        n_jobs=None):
    
    # Build molecule
    mol = gto.Mole()
    mol.build(
        atom=StructurePath,
        basis=BasisSet,
        symmetry=Symmetry,
        spin=Spin,
        charge=Charge
    )
    
    NOrb = len(ActiveSpace)
    
    if Spin==0:
        # RHF
        RHF = scf.RHF(mol)
        scf_energy = RHF.run().e_tot
        NElec = int(sum(RHF.mo_occ[ActiveSpace]))
        try:
            cas = mcscf.CASCI(RHF, NOrb, NElec)
            CASCI_energy = cas.run().e_tot
        except MemoryError:
            CASCI_energy = None
        #
        # Multireference
        #
        
        mc = shci.SHCISCF(RHF, NOrb, NElec)        
    else:
        # UHF
        UHF = scf.UHF(mol)
        scf_energy = UHF.run().e_tot   
        NElec = int(np.sum(UHF.mo_occ.T[ActiveSpace].T))
        try:
            cas = mcscf.CASCI(UHF, NOrb, NElec)
            CASCI_energy = cas.run().e_tot
        except MemoryError:
            CASCI_energy = None    
        mc = shci.SHCISCF(UHF, NOrb, NElec)
    
    
    # CASCI
    print(f"CAS({NElec},{NOrb})")
        
    
    #mc.fcisolver.runtimeDir = "runtime"
    mc.fcisolver.nroots = 1
    mc.fcisolver.davidsonTol = 1e-5
    mc.fcisolver.dE = 1e-10
    if n_jobs is not None:
        mc.fcisolver.mpiprefix = f"mpirun -np {n_jobs}"
    mc.fcisolver.scratchDirectory = "scratch"
    mc.fcisolver.epsilon1 = 1e-5
    mc.fcisolver.epsilon2 = 1e-5
    mc.fcisolver.sweep_iter = [0, 3]
    mc.fcisolver.sweep_epsilon = [1.0e-4, 1.0e-5]
    
    if not os.path.exists(mc.fcisolver.runtimeDir):
        os.mkdir(mc.fcisolver.runtimeDir)
    
    if not os.path.exists(mc.fcisolver.scratchDirectory):
        os.mkdir(mc.fcisolver.scratchDirectory)    
    mc.kernel()
    
    SHCI_energy = mc.e_tot
    
    
    print(f"HF: {scf_energy:.6f} Eh")
    try:
        print(f"CASCI: {CASCI_energy:.6f} Eh")
    except TypeError: 
        print(f"CASCI: {None} Eh")
    print(f"SHCI: {SHCI_energy:.6f} Eh")
    
    # File cleanup
    mc.fcisolver.cleanup_dice_files()
    if os.path.exists(mc.fcisolver.scratchDirectory):
        shutil.rmtree(mc.fcisolver.scratchDirectory)
    print(mc.fcisolver.runtimeDir) 
#   if os.path.exists(mc.fcisolver.runtimeDir):    
#       shutil.rmtree(mc.fcisolver.runtimeDir)
    
    
    datadf = pd.DataFrame.from_dict({"HF":scf_energy,"CASCI":CASCI_energy,"SHCI":SHCI_energy},orient='index').reset_index().rename(columns={"index":"Method",0:"Energy"})
    datadf["Name"] = os.path.basename(StructurePath).replace('.xyz','')
    datadf['Basis Set'] = BasisSet
    return datadf

def run_dice_addon(structure,
                  basis,
                  active_space,
                  sym,
                  spin_sq,
                  charge,
                  n_froz,
                  n_jobs = None,
                  select_cutoff = None,
                  max_iter = None,
                  casci = True
                 ):
    """HCI reference through qiskit-addon-dice-solver.

    casci=False skips the CASCI reference (used when rerunning HCI at other selection cutoffs).

    select_cutoff / max_iter default to the addon's (5e-4 and 10 at the time of writing); the addon hard-codes nPTiter 0,
    so the energy is variational only (no PT2 correction). Converge select_cutoff (and check that max_iter is not what
    stopped the run) before using the result as a reference.
    """
    mol = pyscf.gto.Mole()
    mol.build(
        atom=structure,
        basis=basis,
        symmetry=sym,
        spin=spin_sq,
        charge=charge
    )
    mol.verbose = 0
    s = spin_sq / 2
    total_spin = s * (s + 1)  
    
    if spin_sq==0:
        open_shell=False
    else:
        open_shell=True
    
    print(f"2S {spin_sq}")   
    print(f"S * (S+1) {total_spin}") 
    
    if open_shell:
        scf = pyscf.scf.UHF(mol).run()
    else:
        if np.sum(mol.nelec)<=30 and len(active_space)<=30:
            scf = pyscf.scf.RHF(mol).run()
        else:
            # Increase cycles and remove linear dependence
            mol.max_cycle = 500
            scf = pyscf.scf.RHF(mol).apply(pyscf.scf.addons.remove_linear_dep_).run()
    
        
    
    # Number of frozen orbitals
    n_frozen = n_froz    
     
    # Determine number of orbitals
    
    num_orbitals = len(active_space)
    
    
    active_space = active_space
    mo_occ = scf.mo_occ
    if open_shell:
        n_electrons = int(sum(mo_occ[0][active_space]) + sum(mo_occ[1][active_space]))
    else:
        n_electrons = int(sum(mo_occ[active_space]))
    
    # Determine the number of alpha and beta electrons
    num_elec_a = (n_electrons + mol.spin) // 2
    num_elec_b = (n_electrons - mol.spin) // 2
    
    num_orbitals = num_orbitals
    n_electrons = n_electrons
    num_elec_a = num_elec_a
    num_elec_b = num_elec_b
    
    nelec = (num_elec_a,num_elec_b)
    # Use CASCI code to create the one- and two-electron integrals
    # We also grab the nuclear repulsion energy here
    
    cas = pyscf.mcscf.CASCI(scf, num_orbitals, n_electrons)
    mo = cas.sort_mo(active_space, base=0)
    if casci and np.sum(nelec)<=20 and num_orbitals<=20:
        cas.kernel(mo)
        cas_e = cas.e_tot  # run with the same reordered MOs
    else:     
        cas_e = None

    hcore, nuclear_repulsion_energy = cas.get_h1cas(mo)
    eri = pyscf.ao2mo.restore(1, cas.get_h2cas(mo), num_orbitals) 
    
    # α and β determinants
    orb_range = range(num_orbitals)

    if n_jobs is None:
        astrs = pyscf.fci.cistring.gen_strings4orblist(orb_range,num_elec_a)
        bstrs = pyscf.fci.cistring.gen_strings4orblist(orb_range,num_elec_b)
        SCIResult = solve_sci((astrs,bstrs), hcore, eri, num_orbitals, (num_elec_a,num_elec_b), spin_sq=total_spin)
    else:        
        try:
            print("Running HCI")
            hci_options = {}
            if select_cutoff is not None:
                hci_options['select_cutoff'] = select_cutoff
            if max_iter is not None:
                hci_options['max_iter'] = max_iter
            print(f"HCI options (empty = addon defaults): {hci_options}")
            SCIResult = solve_hci(hcore=hcore, 
                                  eri=eri, 
                                  norb=num_orbitals, 
                                  nelec=(num_elec_a,num_elec_b), 
                                  spin_sq=total_spin,
                                  temp_dir='./',
                                  clean_temp_dir=True,
                                  mpirun_options= ["-quiet", "-np", f"{n_jobs}"],
                                  **hci_options
                                 )
            
            # SCIResult = solve_hci(ci_strs=(astrs,bstrs), 
            #                       hcore=hcore, 
            #                       eri=eri, 
            #                       norb=num_orbitals, 
            #                       nelec=(num_elec_a,num_elec_b), 
            #                       spin_sq=total_spin,
            #                       temp_dir='./',
            #                       clean_temp_dir=True,
            #                       mpirun_options= ["-quiet", "-np", f"{n_jobs}"]
            #                      )
        except TypeError as e:
            print(f"Error {e}\nRemoving Dice mpirun options")
            astrs = pyscf.fci.cistring.gen_strings4orblist(orb_range,num_elec_a)
            bstrs = pyscf.fci.cistring.gen_strings4orblist(orb_range,num_elec_b)
            SCIResult = solve_sci((astrs,bstrs), hcore, eri, num_orbitals, (num_elec_a,num_elec_b), spin_sq=total_spin)
    print(SCIResult) 
    try:
        dice_sci_e = SCIResult[0] + nuclear_repulsion_energy
    except TypeError as e:
        print(f"{e}")
        dice_sci_e = SCIResult.energy + nuclear_repulsion_energy
    try:
        subspace_dimension = np.prod(SCIResult[1].amplitudes.shape)
    except TypeError as e:
        print(f"{e}")
        subspace_dimension = np.prod(SCIResult.sci_state.amplitudes.shape)
    
    print(f"SCF Energy {scf.e_tot:.6f} Eh") 
    print(f"HCI Energy {dice_sci_e:.6f} Eh") 
    name = os.path.basename(structure).replace(".xyz","")
    if casci and np.sum(nelec)<=20 and num_orbitals<=20:
        data_dict = {"HF":scf.e_tot,'CASCI':cas_e,"SCI":dice_sci_e}
        
    else:     
        data_dict = {"HF":scf.e_tot,"SCI":dice_sci_e}
    datadf = pd.DataFrame.from_dict(data_dict,orient='index').reset_index().rename(columns={"index":"Method",0:"Energy"})
    datadf["Subspace_dim"] = subspace_dimension
    datadf["Name"] = name
    datadf['Basis Set'] = basis
    return datadf



class DiceExecutionError(Exception):
    """Custom exception for Dice command line application execution errors."""

    def __init__(self, command, returncode, log_path):
        """Initialize a ``DiceExecutionError`` instance."""
        self.command = command
        self.returncode = returncode
        self.log_path = log_path

        message = (
            f"Command '{command}' failed with return code {returncode}\n"
            f"See the log file at {log_path} for more details."
        )
        super().__init__(message)



def _read_dice_outputs(
    dice_dir: str | Path, norb: int, nelec: tuple[int, int]
) -> tuple[float, SCIState, np.ndarray]:
    """Calculate the estimated ground state energy and average orbitals occupancies from Dice outputs."""
    # Read in the avg orbital occupancies
    spin1_rdm_dice = np.loadtxt(os.path.join(dice_dir, "spin1RDM.0.0.txt"), skiprows=1)
    avg_occupancies = np.zeros(2 * norb)
    for i in range(spin1_rdm_dice.shape[0]):
        if spin1_rdm_dice[i, 0] == spin1_rdm_dice[i, 1]:
            orbital_id = spin1_rdm_dice[i, 0]
            parity = orbital_id % 2
            avg_occupancies[int(orbital_id // 2 + parity * norb)] = spin1_rdm_dice[i, 2]

    # Read in the estimated ground state energy
    file_energy = open(os.path.join(dice_dir, "shci.e"), "rb")
    bytestring_energy = file_energy.read(8)
    energy_dice = struct.unpack("d", bytestring_energy)[0]

    # Construct the SCI wavefunction coefficients from Dice output dets.bin
    occs, amps = _read_wave_function_magnitudes(os.path.join(dice_dir, "dets.bin"))
    ci_strs = _ci_strs_from_occupancies(occs)
    sci_coefficients, ci_strs_a, ci_strs_b = _construct_ci_vec_from_amplitudes(
        amps, ci_strs
    )
    sci_state = SCIState(
        amplitudes=sci_coefficients,
        ci_strs_a=ci_strs_a,
        ci_strs_b=ci_strs_b,
        norb=norb,
        nelec=nelec,
    )

    return energy_dice, sci_state, avg_occupancies


def _call_dice(dice_dir: Path, 
               mpirun_options: Sequence[str] | str | None,
               exec_dir: Path | None
              ) -> None:
    """Navigate to the dice dir, invoke Dice, and navigate back."""
    
    dice_path = os.path.join(exec_dir, "bin", "Dice")
    dice_log_path = os.path.join(dice_dir, "dice_solver_logfile.log")
    if mpirun_options:
        if isinstance(mpirun_options, str):
            mpirun_options = mpirun_options.split()
        dice_call = ["mpirun"] + list(mpirun_options) + [dice_path]
    else:
        dice_call = ["mpirun", dice_path]

    with open(dice_log_path, "w") as logfile:
        process = subprocess.run(
            dice_call, cwd=dice_dir, stdout=logfile, stderr=logfile
        )
    rdm_path = dice_dir / "spin1RDM.0.0.txt"
    # We check this manually because Dice is returning non-zero codes on successful executions,
    # so we can't rely on the status code to tell us whether Dice executed succesfully. Unclear
    # if this only happens on Dice/Riken branch.
    if not os.path.exists(rdm_path):
        raise DiceExecutionError(
            command=dice_call,
            returncode=process.returncode,
            log_path=dice_log_path,
        )


def _write_input_files(
    active_space_path: str | Path,
    norb: int,
    num_up: int,
    num_dn: int,
    dice_dir: str | Path,
    spin_sq: float | None,
    select_cutoff: float | None = 1e-5,
    energy_tol: float | None = 1e-10,
    max_iter: int | None = 10,
) -> None:
    """Prepare the Dice inputs in the specified directory."""
    ### Move the FCI Dump to dice dir if it's not already there. ###
    dice_fci_path = Path(dice_dir) / "fcidump.txt"
    if not os.path.exists(dice_fci_path):
        shutil.copy(active_space_path, dice_fci_path)
    ### Write the input.dat ###
    num_elec = num_up + num_dn
    # Return only the lowest-energy state
    nroots = "nroots 1\n"
    # Spin squared
    spin = f"spin {spin_sq}\n" if spin_sq is not None else ""
    # Path to active space dump
    orbitals = "orbitals fcidump.txt\n"
    # GMJ return this to normal Dice behavior
    schedule = f"schedule\n0 {select_cutoff}\nend\n"
    # Floating point tolerance for Davidson solver
    davidson_tol = "davidsonTol 1e-5\n"
    # Energy floating point tolerance
    de = f"dE {energy_tol}\n"
    # The maximum number of HCI iterations to perform
    maxiter = f"maxiter {max_iter}\n"
    # We don't want Dice to be noisyu for now so we hard code noio
    noio = "noio\n"
    # The number of determinants to write as output. We always want all of them.
    # Cap the number of determinants returned to the largest possible `int` value in C
    dim = min(2147483647, math.comb(norb, num_up) * math.comb(norb, num_dn))
    write_best_determinants = f"writeBestDeterminants {dim}\n"
    # Number of perturbation theory parameters. Must be 0.
    n_pt_iter = "nPTiter 0\n"
    # Requested reduced density matrices
    rdms = "DoSpinRDM\nDoRDM\nDoSpinOneRDM\nDoOneRDM\n"
    # Number of electrons
    nocc = f"nocc {num_elec}\n"
    # An input which will be ignored by the modified Dice application.
    # This still needs to be present to prevent Dice from breaking.
    dummy_det = " ".join([str(i) for i in range(num_elec)]) + "\nend"
    input_list = [
        nroots,
        spin,
        orbitals,
        schedule,
        davidson_tol,
        de,
        maxiter,
        noio,
        write_best_determinants,
        n_pt_iter,
        rdms,
        nocc,
        dummy_det,
    ]
    file1 = open(os.path.join(dice_dir, "input.dat"), "w")
    file1.writelines(input_list)
    file1.close()




def _integer_to_bytes(n: int) -> bytes:
    """
    Pack an integer into 16 bytes.

    The 16 is hard-coded because that is what the modified Dice branch
    expects currently.
    """
    return int(n).to_bytes(16, byteorder="big")


def _ci_strs_to_bytes(ci_strs: np.ndarray) -> list[bytes]:
    """Convert a list of CI strings into a list of bytes."""
    byte_list = []
    for ci_str in ci_strs:
        byte_list.append(_integer_to_bytes(ci_str))
    return byte_list


def _read_wave_function_magnitudes(
    filename: str | Path,
) -> tuple[list[str], list[float]]:
    """Read the wavefunction magnitudes from binary file output from Dice."""
    file2 = open(filename, "rb")

    # Read 32 bit integers describing the # dets and # orbs
    det_bytes = file2.read(4)
    num_dets = struct.unpack("i", det_bytes)[0]
    norb_bytes = file2.read(4)
    num_orb = struct.unpack("i", norb_bytes)[0]

    occupancy_strs = []
    amplitudes = []
    for i in range(2 * num_dets):
        # read the wave function amplitude
        if i % 2 == 0:
            # Read the double-precision float describing the amplitude
            wf_bytes = file2.read(8)
            wf_amplitude = struct.unpack("d", wf_bytes)[0]
            amplitudes.append(wf_amplitude)
        else:
            b = file2.read(num_orb)
            occupancy_strs.append(str(b)[2:-1])

    return occupancy_strs, amplitudes


def _bitstring_from_occupancy_str(occupancy_str: str) -> np.ndarray:
    """Convert an occupancy string into a bit array."""
    norb = len(occupancy_str)
    bitstring = np.zeros(2 * norb, dtype=bool)
    for i in range(len(occupancy_str)):
        if occupancy_str[i] == "2":
            bitstring[i] = 1
            bitstring[i + norb] = 1
        if occupancy_str[i] == "a":
            bitstring[i] = 1
        if occupancy_str[i] == "b":
            bitstring[i + norb] = 1

    return bitstring


def _ci_strs_from_occupancies(occupancy_strs: list[str]) -> list[list[int]]:
    """Convert occupancies to CI strings."""
    norb = len(occupancy_strs[0])
    ci_strs = []
    for occ in occupancy_strs:
        bitstring = _bitstring_from_occupancy_str(occ)
        bitstring_a = bitstring[:norb]
        bitstring_b = bitstring[norb:]
        ci_str_a = sum(b << i for i, b in enumerate(bitstring_a))
        ci_str_b = sum(b << i for i, b in enumerate(bitstring_b))
        ci_str = [ci_str_a, ci_str_b]
        ci_strs.append(ci_str)

    return ci_strs


def _construct_ci_vec_from_amplitudes(
    amps: list[float], ci_strs: list[list[int]]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Construct wavefunction amplitudes from CI strings and their associated amplitudes."""
    strs_a, strs_b = zip(*ci_strs)
    uniques_a = np.unique(strs_a)
    uniques_b = np.unique(strs_b)
    num_dets_a = len(uniques_a)
    num_dets_b = len(uniques_b)
    ci_vec = np.zeros((num_dets_a, num_dets_b))
    ci_strs_a = np.zeros(num_dets_a, dtype=np.int64)
    ci_strs_b = np.zeros(num_dets_b, dtype=np.int64)

    ci_str_map_a = {uni_str: i for i, uni_str in enumerate(uniques_a)}
    ci_str_map_b = {uni_str: i for i, uni_str in enumerate(uniques_b)}

    for amp, ci_str in zip(amps, ci_strs):
        ci_str_a, ci_str_b = ci_str
        i = ci_str_map_a[ci_str_a]
        j = ci_str_map_b[ci_str_b]

        ci_vec[i, j] = amp

        ci_strs_a[i] = uniques_a[i]
        ci_strs_b[j] = uniques_b[j]

    return ci_vec, ci_strs_a, ci_strs_b


def run_dice(structure,
    basis,
    active_space,
    sym,
    spin_sq,
    charge,
    n_froz,
    n_jobs = None,
    select_cutoff: float = 1e-4,
    energy_tol: float = 1e-10,
    max_iter: int = 10,
    temp_dir: str | Path | None = None,
    clean_temp_dir: bool = True,      
    exec_dir: Path | None = None
):
    mpirun_options= ["-quiet", "-np", f"{n_jobs}"]
    mol = pyscf.gto.Mole()
    mol.build(
        atom=structure,
        basis=basis,
        symmetry=sym,
        spin=spin_sq,
        charge=charge
    )
    mol.verbose = 0
    s = spin_sq / 2
    total_spin = s * (s + 1)  
    
    if spin_sq==0:
        open_shell=False
    else:
        open_shell=True
        
    if open_shell:
        scf = pyscf.scf.UHF(mol).run()
    else:
        scf = pyscf.scf.RHF(mol).run()
    
        
    
    # Number of frozen orbitals
    n_frozen = n_froz    
     
    # Determine number of orbitals
    
    num_orbitals = len(active_space)
    
    
    active_space = active_space
    mo_occ = scf.mo_occ
    if open_shell:
        n_electrons = int(sum(mo_occ[0][active_space]) + sum(mo_occ[1][active_space]))
    else:
        n_electrons = int(sum(mo_occ[active_space]))
    
    # Determine the number of alpha and beta electrons
    num_elec_a = (n_electrons + mol.spin) // 2
    num_elec_b = (n_electrons - mol.spin) // 2
    
    num_orbitals = num_orbitals
    n_electrons = n_electrons
    num_elec_a = num_elec_a
    num_elec_b = num_elec_b
    
    nelec = (num_elec_a,num_elec_b)
    # Use CASCI code to create the one- and two-electron integrals
    # We also grab the nuclear repulsion energy here
    if np.sum(nelec)<=20 and num_orbitals<=20:
        cas = pyscf.mcscf.CASCI(scf, num_orbitals, n_electrons).run()
    else:     
        cas = pyscf.mcscf.CASCI(scf, num_orbitals, n_electrons)
    
    mo = cas.sort_mo(active_space, base=0)
    hcore, nuclear_repulsion_energy = cas.get_h1cas(mo)
    eri = pyscf.ao2mo.restore(1, cas.get_h2cas(mo), num_orbitals) 

    # Set up the temp directory
    temp_dir = temp_dir or tempfile.gettempdir()
    dice_dir = Path(tempfile.mkdtemp(prefix="dice_cli_files_", dir=temp_dir))

    # Write the integrals out as an FCI dump for Dice command line app
    active_space_path = dice_dir / "fcidump.txt"
    tools.fcidump.from_integrals(active_space_path, hcore, eri, num_orbitals, nelec)    
    
    _write_input_files(
        active_space_path=active_space_path,
        norb=num_orbitals,
        num_up=num_elec_a,
        num_dn=num_elec_b,
        dice_dir=dice_dir,
        spin_sq=spin_sq,
        select_cutoff=select_cutoff,
        energy_tol=energy_tol,
        max_iter=max_iter,
    )   
    # Navigate to dice dir and call Dice
    _call_dice(dice_dir, mpirun_options,exec_dir)

    # Read and convert outputs
    e_dice, sci_state, avg_occupancies = _read_dice_outputs(dice_dir, num_orbitals, nelec)

    # Clean up the temp directory of intermediate files, if desired
    if clean_temp_dir:
        shutil.rmtree(dice_dir)

    name = os.path.basename(structure).replace(".xyz","")
    datadf = pd.DataFrame.from_dict({"HF":scf.e_tot,"CASCI":cas.e_tot,"SCI":e_dice+nuclear_repulsion_energy},orient='index').reset_index().rename(columns={"index":"Method",0:"Energy"})
    
    datadf["Name"] = name
    datadf['Basis Set'] = basis
    return datadf  


def _load_dmrgscf():
    """Import PySCF's dmrgscf lazily, pointed at block2main, without needing its settings.py."""
    from pyscf import __config__
    blockexe = shutil.which("block2main")
    if blockexe is None:
        raise RuntimeError("block2main not found on PATH (pip install block2)")
    __config__.dmrgscf_BLOCKEXE = blockexe
    __config__.dmrgscf_BLOCKSCRATCHDIR = lib.param.TMPDIR
    __config__.dmrgscf_MPIPREFIX = ''
    from pyscf.dmrgscf import dmrgci
    dmrgci.settings.BLOCKEXE = blockexe
    dmrgci.settings.MPIPREFIX = ''
    return dmrgci


def run_DMRG(structure,
                  basis,
                  active_space,
                  sym,
                  spin_sq,
                  charge,
                  n_froz,
                  n_jobs = None,
                  max_bond_dim = 1000
                 ):
    dmrgci = _load_dmrgscf()
    mol = gto.Mole()
    mol.build(
        atom=structure,
        basis=basis,
        symmetry=sym,
        spin=spin_sq,
        charge=charge
    )
    mol.verbose = 0
    s = spin_sq / 2
    total_spin = s * (s + 1)  
    
    if spin_sq==0:
        open_shell=False
    else:
        open_shell=True
    
    print(f"2S {spin_sq}")   
    print(f"S * (S+1) {total_spin}") 
    
    if open_shell:
        HF = scf.UHF(mol).run()
    else:
        if np.sum(mol.nelec)<=30 and len(active_space)<=30:
            HF = scf.RHF(mol).run()
        else:
            # Increase cycles and remove linear dependence
            mol.max_cycle = 500
            HF = scf.RHF(mol).apply(scf.addons.remove_linear_dep_).run()
    
        
    
    # Number of frozen orbitals
    n_frozen = n_froz    
     
    # Determine number of orbitals
    
    num_orbitals = len(active_space)
    
    
    active_space = active_space
    mo_occ = HF.mo_occ
    if open_shell:
        n_electrons = int(sum(mo_occ[0][active_space]) + sum(mo_occ[1][active_space]))
    else:
        n_electrons = int(sum(mo_occ[active_space]))
    
    # Determine the number of alpha and beta electrons
    num_elec_a = (n_electrons + mol.spin) // 2
    num_elec_b = (n_electrons - mol.spin) // 2
    
    num_orbitals = num_orbitals
    n_electrons = n_electrons
    num_elec_a = num_elec_a
    num_elec_b = num_elec_b
    
    nelec = (num_elec_a,num_elec_b)
    # Load the OpenMP library (usually libomp on macOS/brew)
#   try:
#       omp = ctypes.CDLL("libomp.dylib")
#   except OSError:
#       # Fallback for different installations
#       omp = ctypes.CDLL("libgomp.dylib")
    
    # Call the function to get max threads
    #num_threads = omp.omp_get_max_threads()
    # print(f"OMP Max Threads: {num_threads}")
    mc = mcscf.CASCI(HF, num_orbitals, nelec)
    mc.fcisolver = dmrgci.DMRGCI(mol, maxM=max_bond_dim, tol=1E-10)
    mc.fcisolver.runtimeDir = lib.param.TMPDIR
    mc.fcisolver.scratchDirectory = lib.param.TMPDIR
    # Derive available memory from SLURM allocation (in GB), with fallback
    slurm_mem_per_cpu_mb = int(os.environ.get("SLURM_MEM_PER_CPU", 4000))  # MB
    slurm_cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", 1))
    total_mem_gb = (slurm_mem_per_cpu_mb * slurm_cpus) // 1000
    
    # Leave ~10% headroom for PySCF, OS, etc.
    block2_mem_gb = int(total_mem_gb * 0.85)
    
    mc.fcisolver.mpiprefix = ''   # ADD THIS — prevent nested srun
    mc.fcisolver.memory = block2_mem_gb
    mc.fcisolver.extraline = ['symmetrize_ints 1e-6']  # relax from 1e-10; safe for D2h subgroup
    mc.fcisolver.threads = int(os.environ.get("OMP_NUM_THREADS", 1))  # default prevents TypeError
    
    mc.canonicalization = True
    mc.natorb = True
    total_energy = mc.kernel()[0]
    return total_energy    
