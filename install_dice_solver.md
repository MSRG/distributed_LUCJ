# How to install Qiskit addon: Dice eigensolver


Tips for Digital Research Alliance of Canada (the Alliance) clusters:

- Do not use their boost
```
module use boost-mpi
module use open-mpi
```

- Make Dice
```bash
make LDFLAGS="-L$EBROOTBOOST/lib" CXXFLAGS="-I$EBROOTBOOST/include" -j$(nproc) Dice
```

- Use `--no-index` flag
```bash
pip install -e . --no-index
```

- Use the following requirements

```python
ffsim==0.0.54+computecanada
jax
jaxlib
matplotlib
networkx
numpy
opt_einsum
pandas
pillow
pyscf==2.7.0+computecanada
qiskit==2.0.2+computecanada
qiskit_addon_cutting==0.10.0+computecanada
qiskit_addon_sqd==0.11.0+computecanada
qiskit_ibm_runtime==0.40.0+computecanada
rustworkx
scipy
seaborn
sympy
tqdm
h5py
```
