# How to install Qiskit addon: Dice eigensolver


Tips for Digital Research Alliance of Canada (the Alliance) clusters:

- Do not use their boost
```
module use boost-mpi
```

- Make Dice
```bash
make LDFLAGS="-L$EBROOTBOOST/lib" CXXFLAGS="-I$EBROOTBOOST/include" -j$(nproc) Dice
```

- Use `--no-index` flag
```bash
pip install -e . --no-index
```
