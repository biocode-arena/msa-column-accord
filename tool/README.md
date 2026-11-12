Build and run:

```
bash build.sh
./run.sh input.fasta output.afa 8
```

Requires a C++17 compiler and OpenMP. The offline build produces `aligner` in this directory. The run accepts a positive thread budget and writes an aligned FASTA containing all original sequences and headers. It can run with this directory read-only after the build.

The implementation combines affine-gap posterior probabilities from three substitution models, weighted consistency, progressive profile alignment, and iterative refinement. It includes sparse methods for large families and long insertions. `NOTES.md` describes the algorithm, resource limits, development results, and exact validation commands.

Python files and `check.cpp` are development checks, not runtime dependencies. No prebuilt executable is part of the submission.
