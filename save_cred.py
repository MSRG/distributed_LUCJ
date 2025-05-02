from qiskit_ibm_runtime import QiskitRuntimeService
 
token = '9e361338c3fa6f015a770877ef9cfc6481ff3ca1237776a667023b57231dc3a8eb5d0e64c01f28dd5dadd783fb7a6fa51fbe671b68fd2dbf956bd435e0a6145f'
QiskitRuntimeService.save_account(
  token=token,
  channel="ibm_quantum"
)
