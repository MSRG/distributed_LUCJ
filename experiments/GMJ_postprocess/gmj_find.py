import json
jobid=str(input())

meta=f"./results/metadata/{jobid}_meta.json"

with open(meta,'r') as file:
    metadata = json.load(file)


print('n_qubits',metadata['circuit_params']['n_qubits'])
print('two_qubit_count',metadata['circuit_params']['two_qubit_count'])
print('two_qubit_depth',metadata['circuit_params']['two_qubit_depth'])
