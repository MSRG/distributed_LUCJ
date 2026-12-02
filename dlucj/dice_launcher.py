"""Configurable MPI launcher for the Dice executable.

qiskit-addon-dice-solver hard-codes ``mpirun`` when it starts Dice. On Fir, ``mpirun`` fails inside
batch jobs (Slurm defaults to PMIx and presets ``OMPI_MCA_plm_slurm_args=--external-launcher``),
while ``srun --mpi=pmix --overlap -n N Dice`` works (test job 1054538, 2026-10-28).

Set ``DLUCJ_DICE_LAUNCHER`` to choose the launcher, e.g. on Fir:

    export DLUCJ_DICE_LAUNCHER="srun --mpi=pmix --overlap"

Unset, Dice is started with ``mpirun`` exactly as before (Nibi), and the add-on is not touched.

On Fir, Dice intermittently segfaults right after OpenMPI's shared-memory BTL fails to open its
backing file (35 diatomic jobs, 2026-10-28), while earlier Dice calls in the same job succeed. A
failed call is therefore retried up to ``DLUCJ_DICE_ATTEMPTS`` times (default 3).
"""
import os
import shlex
import subprocess
from collections.abc import Sequence
from pathlib import Path

LAUNCHER_ENV = "DLUCJ_DICE_LAUNCHER"
ATTEMPTS_ENV = "DLUCJ_DICE_ATTEMPTS"


def dice_command(dice_path: str, mpirun_options: Sequence[str] | str | None) -> list[str]:
    """Build the command that starts Dice, translating mpirun options for srun."""
    launcher = shlex.split(os.environ.get(LAUNCHER_ENV, "mpirun"))
    if isinstance(mpirun_options, str):
        mpirun_options = mpirun_options.split()
    options = list(mpirun_options or [])
    if os.path.basename(launcher[0]) == "srun":
        # srun spells the rank count -n and has no -quiet
        options = ["-n" if o == "-np" else o for o in options if o != "-quiet"]
    return launcher + options + [dice_path]


def install() -> None:
    """Make qiskit-addon-dice-solver start Dice with the configured launcher.

    Only replaces the add-on's ``_call_dice`` when ``DLUCJ_DICE_LAUNCHER`` is set.
    """
    if not os.environ.get(LAUNCHER_ENV):
        return
    import qiskit_addon_dice_solver.dice_solver as dice_solver

    if getattr(dice_solver._call_dice, "_dlucj_launcher", False):
        return
    script_dir = os.path.dirname(os.path.abspath(dice_solver.__file__))
    dice_path = os.path.join(script_dir, "bin", "Dice")

    def _call_dice(dice_dir: Path, mpirun_options: Sequence[str] | str | None) -> None:
        dice_call = dice_command(dice_path, mpirun_options)
        dice_log_path = os.path.join(dice_dir, "dice_solver_logfile.log")
        attempts = max(1, int(os.environ.get(ATTEMPTS_ENV, "3")))
        with open(dice_log_path, "w") as logfile:
            for attempt in range(1, attempts + 1):
                logfile.write(f"=== Dice attempt {attempt}/{attempts}\n")
                logfile.flush()
                process = subprocess.run(dice_call, cwd=dice_dir, stdout=logfile, stderr=logfile)
                # Dice can return non-zero on success, so check for its RDM output as the add-on does
                if os.path.exists(Path(dice_dir) / "spin1RDM.0.0.txt"):
                    return
                print(f"Dice attempt {attempt}/{attempts} failed (return code {process.returncode})")
        raise dice_solver.DiceExecutionError(
            command=dice_call, returncode=process.returncode, log_path=dice_log_path
        )

    _call_dice._dlucj_launcher = True
    dice_solver._call_dice = _call_dice
    print(f"Dice launcher: {os.environ[LAUNCHER_ENV]}")
