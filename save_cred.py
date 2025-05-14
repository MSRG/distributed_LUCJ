from qiskit_ibm_runtime import QiskitRuntimeService
from apikeys import adi_work_ibmq as ibm_pri, adi_proj_ibmq as ibm_sec, \
                    adi_uoft_ibmq as ibm_tri, adi_pinq_ibmq as ibm_qua


# Script to quickly switch between IBM accounts
token = int(input('Configure Primary(1)/Secondary(2)/Tertiary(3)/Quaternary(4) Account: '))
inst = int(input('Configure Default(0)/MSRG(1) Instance:'))
if token == 1:
    print('Configuring Primary')
    token = ibm_pri

elif token == 2:
    print('Configuring Secondary')
    token = ibm_sec
    
elif token == 3:
    print('Configuring Tertiary')
    token = ibm_tri

elif token == 3:
    print('Configuring Tertiary')
    token = ibm_tri
    
elif token == 4:
    print('Configuring Quaternary')
    token = ibm_qua

print('...')

if inst == 1:
    QiskitRuntimeService.save_account(
      token=token,
      instance = 'pinq-quebec-hub/univ-toronto/pr-hans-arno-jac',
      channel="ibm_quantum",
      overwrite=True
    )
    
elif inst == 0:
    QiskitRuntimeService.save_account(
      token=token,
      channel="ibm_quantum",
      overwrite=True
    )

print('Configured!')