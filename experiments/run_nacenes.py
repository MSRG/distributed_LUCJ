from helper_functions import ExperimentManager

crn = "crn:v1:bluemix:public:quantum-computing:us-east:a/d2c50f33c43a44abb94280706332351d:21577587-df3e-4814-9e65-9c35f3e49ac9::"
handler = ExperimentManager('jrm_diatomics.db', backend_name=r'ibm_quebec', instance=crn, channel='ibm_quantum_platform')

mol='decacene'
layers=1
nelec=42
norb=nelec

handler.send_job(mol, 'STO-3G', layers, shots=100000, distributed=True, pattern='alltoall', device='statevector', verbose=False, n_electrons=nelec, n_orbitals=norb, optimization_level=2)
