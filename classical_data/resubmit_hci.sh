#!/bin/bash
# Resubmit only the 26 HCI jobs that OOM-killed (not the 6 that already succeeded), with bumped memory.
set -e
cd ~/scratch/distributed_LUCJ/classical_data
top=$(pwd)

submit() { cd "$top/$1" && sbatch "$2" && cd "$top"; }

submit hchains/STO-3G/H26   run_hci_1e-06.sh
submit hchains/cc-pVDZ/H26  run_hci_1e-06.sh
submit hchains/cc-pVTZ/H26  run_hci_1e-06.sh

submit hchains/STO-3G/H34   run_hci_1e-05.sh
submit hchains/STO-3G/H34   run_hci_1e-06.sh
submit hchains/cc-pVDZ/H34  run_hci_1e-06.sh
submit hchains/cc-pVTZ/H34  run_hci_1e-06.sh

submit hchains/STO-3G/H42   run_hci_1e-05.sh
submit hchains/STO-3G/H42   run_hci_1e-06.sh
submit hchains/cc-pVDZ/H42  run_hci_1e-05.sh
submit hchains/cc-pVDZ/H42  run_hci_1e-06.sh
submit hchains/cc-pVTZ/H42  run_hci_1e-06.sh

submit hchains/STO-3G/H50   run_hci_1e-05.sh
submit hchains/STO-3G/H50   run_hci_1e-06.sh
submit hchains/cc-pVDZ/H50  run_hci_1e-05.sh
submit hchains/cc-pVDZ/H50  run_hci_1e-06.sh
submit hchains/cc-pVTZ/H50  run_hci_1e-05.sh
submit hchains/cc-pVTZ/H50  run_hci_1e-06.sh

submit nacenes/STO-3G/undecacene    run_hci_1e-05.sh
submit nacenes/STO-3G/undecacene    run_hci_1e-06.sh
submit nacenes/STO-3G/dodecacene    run_hci_1e-05.sh
submit nacenes/STO-3G/dodecacene    run_hci_1e-06.sh
submit nacenes/STO-3G/icosacene     run_hci_1e-05.sh
submit nacenes/STO-3G/icosacene     run_hci_1e-06.sh
submit nacenes/STO-3G/henicosacene  run_hci_1e-05.sh
submit nacenes/STO-3G/henicosacene  run_hci_1e-06.sh

echo "Submitted 26 jobs."
