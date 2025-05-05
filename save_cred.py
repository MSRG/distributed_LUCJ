# from qiskit_ibm_runtime import QiskitRuntimeService
 
# token = '3f3d75cbdaad60712133d24806876e8c33da06c6fd68c78767921bce436a9169b6caafbad8a9b44bff5696c691d09ab46a6d9e00e3e7c6d43bc5816a098f4329'
# QiskitRuntimeService.save_account(
#   token=token,
#   channel="ibm_quantum"
# )
from qiskit_ibm_runtime import QiskitRuntimeService

token='3f3d75cbdaad60712133d24806876e8c33da06c6fd68c78767921bce436a9169b6caafbad8a9b44bff5696c691d09ab46a6d9e00e3e7c6d43bc5816a098f4329'

QiskitRuntimeService.save_account(
  token=token,
  channel="ibm_quantum",
  overwrite=True
)

# Or save your credentials on disk.
# QiskitRuntimeService.save_account(channel='ibm_quantum', instance='ibm-q/open/main', token='3f3d75cbdaad60712133d24806876e8c33da06c6fd68c78767921bce436a9169b6caafbad8a9b44bff5696c691d09ab46a6d9e00e3e7c6d43bc5816a098f4329')