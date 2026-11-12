The submitted tool is an original, self-contained C++17 protein multiple sequence aligner. Build and run it with:

```
bash align/build.sh
align/run.sh <in.fasta> <out.afa> <threads>
```

The build needs a C++17 compiler and OpenMP. It uses no downloaded assets, package installations, alignment libraries, external alignment programs, or network access. All runtime computation is in C++; Python scripts are development checks only. Standard BLOSUM62, BLOSUM45, and Gonnet substitution tables are numerical data embedded in the source. No GPU is used. The executable is rebuilt from source, not included in the submission. Static linking of the C++ and GCC support runtimes avoids a compiler/runtime version mismatch encountered during the first build.

Algorithm

1. Parse FASTA, retaining complete headers and every ungapped residue. Residues are uppercased; accepted input gap characters are `-~.+#`. Unknown amino acids receive a neutral-to-unfavorable score. U and O are scored like C and K, while their output letters remain U and O.
2. Convert each substitution table to a reversible residue transition kernel using standard amino-acid background frequencies. Symmetric scaling makes the joint probabilities have the specified background marginals. Interpolate between adjacent integer powers of the kernel to represent different evolutionary distances, then convert back to log odds.
3. Compute residue-match posterior probabilities by summing over global alignment paths with affine gaps. This is a Boltzmann distribution over alignment paths, normalized by a forward/backward partition function. The default averages three models:

   | Matrix | Kernel distance | Gap open | Gap extension | Long-gap open / extension |
   |---|---:|---:|---:|---:|
   | BLOSUM62 | 1.8 | 11.0 | 0.8 | disabled |
   | BLOSUM45 | 1.2 | 8.8 | 0.8 | 22.0 / 0.08 |
   | Gonnet | 1.0 | 13.2 | 0.8 | disabled |

   Costs are in half-bit units, multiplied by ln(2)/2 in the partition calculation. A gap of length L costs open + (L-1)*extension. Terminal gaps use open 2.0 and extension 0.1 in every model. The long-gap model has a second pair of insertion states. Only the match-state forward matrix is retained; gap states and backward values use rolling rows. Log-sum-exp uses an interpolated lookup table with 1024 samples per natural-log unit, truncated at a difference of 16. Posterior entries below 0.005 are discarded.
4. Estimate pair similarity by maximum expected pair-alignment accuracy divided by the shorter sequence length. Build an average-linkage guide tree. Sequence weights are the square root of fair-proportion branch contributions (branch length divided among descendant leaves), normalized to sum to the sequence count.
5. Run two sparse consistency passes. For pair a,b, combine its direct posterior with products P(a,k)P(k,b) through at most 32 intermediates. Their weights are the sequence weight of k times min(similarity(a,k), similarity(b,k)) squared. Direct evidence has weight 2; divide by the total weight. Retain sparse entries and their transposes. Raise the resulting affinities to power 0.75 to give weaker homologous matches more influence.
6. Align profiles progressively. A column-pair score sums cross-profile residue affinities multiplied by the corresponding sequence weights. Profile gaps have opening cost 0.05 times the product of total profile weights, zero extension cost, and free terminal gaps. Above 25 million cells, an equivalent sparse weighted-chain formulation uses a Fenwick tree and diagonal states instead of a rectangular score/trace matrix.
7. Refine for up to 60 split/rejoin steps: guide-tree splits ordered by balance, then singleton splits, then deterministic random bipartitions. Remove all-gap columns within each half before realignment. Check output residue order and completeness.

Resource handling

Independent pair calculations and consistency updates use OpenMP and never request more workers than the supplied thread argument. Large jobs reduce the ensemble to BLOSUM62 with an additional 26.0/0.08 long-gap state. Above eight billion pairwise cells at eight threads, a graph of reduced-alphabet four-mer neighbors and 2–12 diverse landmarks selects expensive pair calculations; consistency supplies indirect matches for omitted pairs. Guide similarities are recomputed after this sparse calculation.

Rows retain at most 128 entries, with a smaller data-dependent limit for large families. Estimated consistency storage above 4.5 GB disables that optional stage. Dense pair rectangles are limited to 100 million cells, and concurrent forward matrices are budgeted to about 4.5 GB. Larger pairs are partitioned using an ordered chain of exact five-residue seeds with supporting flank scores. Oversized regions without anchors contribute no match constraints; their residues still appear in the output. Internal time guards stop optional work before the benchmark caps. Allocation failures have conservative fallbacks.

A timed run writes only the requested output file and creates its parent directory if needed. It creates no scratch or cache files and does not modify the tool directory. Build output stays inside `align/`.

Development validation

The official scorer on all eight public development families reports TC 0.5547097351 and SP 0.7501577858, covering 832 reference core columns. All integrity checks pass. A normal development run took 1.36 seconds summed across those families.

Mathematical checks compare forward/backward probabilities with exhaustive path enumeration for both gap models, including empty and single-residue boundaries. They also compare sparse and rectangular profile objectives on 300 randomized cases. These pass, including under AddressSanitizer and UndefinedBehaviorSanitizer.

The 142-sequence synthetic stress case adds substitutions, terminal extensions, and internal insertions to public input sequences. The final default completed in 88.51 seconds with peak RSS 3,471,972 KiB (3.31 GiB). A forced sparse-pair-graph run completed in 14.21 seconds with peak RSS 446,060 KiB; both preserved all sequences. A four-sequence case with lengths 12,000–19,500 tested seed partitioning and passed in 0.69 seconds. A 13,000-residue case with no useful pair support and unusual residue letters also passed.

`preflight.py` copies source to a fresh directory whose path contains spaces, builds it, makes the tool tree read-only, copies only input FASTA files, and runs with eight pinned CPUs and a 16 GiB address-space limit. It scores output using the supplied official development scorer. Final preflight results are appended after the last check.

Exact build, scoring, and validation commands executed

The working directory was `/tmp/nbb-25728229/20260909T014456996036_msa_codex_agent/work`. The development driver uses the supplied paths `/tmp/nbb-25728229/20260909T014456996036_msa_codex_agent/dev/mini` and `/tmp/nbb-25728229/20260909T014456996036_msa_codex_agent/score.py`.

```
chmod +x align/build.sh align/run.sh
bash align/build.sh
align/run.sh /tmp/nbb-25728229/20260909T014456996036_msa_codex_agent/dev/mini/BB11001/in.fasta /tmp/initial.afa 8
python3 align/devtest.py /tmp/align-baseline
python3 align/experiment.py /tmp/align-sweep1 align/sweep1.json
python3 align/experiment.py /tmp/align-sweep2 align/sweep2.json
python3 align/experiment.py /tmp/align-sweep3 align/sweep3.json
python3 align/experiment.py /tmp/align-sweep4 align/sweep4.json
python3 align/experiment.py /tmp/align-sweep5 align/sweep5.json
python3 align/experiment.py /tmp/align-sweep6 align/sweep6.json
python3 align/experiment.py /tmp/align-sweep7 align/sweep7.json
python3 align/experiment.py /tmp/align-sweep8 align/sweep8.json
ALIGN_SPARSE_PROFILE=1 python3 align/devtest.py /tmp/align-sparse-profile
python3 align/devtest.py /tmp/align-resource-dev
python3 align/experiment.py /tmp/align-sweep9 align/sweep9.json
python3 align/devtest.py /tmp/align-rolling-dev
python3 align/experiment.py /tmp/align-sweep10 align/sweep10.json
python3 align/experiment.py /tmp/align-sweep11 align/sweep11.json
python3 align/experiment.py /tmp/align-sweep12 align/sweep12.json
python3 align/preflight.py
python3 align/experiment.py /tmp/align-sweep13 align/sweep13.json
python3 align/experiment.py /tmp/align-sweep14 align/sweep14.json
g++ -O2 -std=c++17 -fopenmp -static-libstdc++ -static-libgcc align/check.cpp -o align/check
align/check
g++ -std=c++17 -fopenmp -Wall -Wextra -fsyntax-only align/align.cpp
g++ -O3 -std=c++17 -fopenmp -static-libstdc++ -static-libgcc -DNDEBUG -DLOG_TABLE_BITS=8 align/align.cpp -o align/aligner-fast
g++ -O2 -std=c++17 -fopenmp -static-libstdc++ -static-libgcc -DLOG_TABLE_BITS=8 align/check.cpp -o align/check-fast
align/check-fast
ALIGN_TEST_BINARY="$PWD/align/aligner-fast" python3 align/devtest.py /tmp/align-fast-dev
python3 align/stress.py long /tmp/align-long.fasta
ALIGN_VERBOSE=1 /usr/bin/time -v align/run.sh /tmp/align-long.fasta /tmp/align-long.afa 8
python3 align/stress.py check /tmp/align-long.fasta /tmp/align-long.afa
python3 align/stress.py empty_support /tmp/align-empty-support.fasta
align/run.sh /tmp/align-empty-support.fasta /tmp/align-empty-support.afa 8
python3 align/stress.py check /tmp/align-empty-support.fasta /tmp/align-empty-support.afa
/usr/bin/time -v align/run.sh /tmp/align-stress-142.fasta /tmp/align-stress-142.afa 8
ALIGN_VERBOSE=1 /usr/bin/time -v align/run.sh /tmp/align-stress-142.fasta /tmp/align-stress-142-limited.afa 8
python3 align/devtest.py /tmp/align-final-dev
ALIGN_VERBOSE=1 /usr/bin/time -v align/run.sh /tmp/align-stress-142.fasta /tmp/align-stress-142-final.afa 8
python3 align/stress.py check /tmp/align-stress-142.fasta /tmp/align-stress-142-final.afa
ALIGN_PAIR_BUDGET=1000000 ALIGN_VERBOSE=1 /usr/bin/time -v align/run.sh /tmp/align-stress-142.fasta /tmp/align-stress-142-graph.afa 8
python3 align/stress.py check /tmp/align-stress-142.fasta /tmp/align-stress-142-graph.afa
g++ -O1 -g -std=c++17 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer -static-libasan -static-libubsan -static-libstdc++ -static-libgcc align/check.cpp -o align/check-san
ASAN_OPTIONS=detect_leaks=0 align/check-san
```

Sweep JSON files contain the exact per-run environment overrides. Builds were repeated after source changes. Earlier sweeps used the defaults at that development stage: sweeps 1–6 had no ensemble or profile gap cost unless specified; sweeps 7–11 preceded the final sequence-weight/consistency defaults; sweeps 12–14 preceded the final posterior exponent. Optional experimental switches remain in the source for inspection. Secondary propensities, profile reestimation, profile substitution mixing, and strongest-bridge consistency are disabled in the submitted default.

Final checks and packaging

The final fresh-copy preflight passed all 8 families: TC 0.5547097351, SP 0.7501577858, 1.34 seconds summed wall time, with eight pinned CPUs and a 16 GiB address-space limit. Runtime source files match the tested fresh copy byte for byte. Seven parser/integrity cases, including empty rows, whitespace, input gaps, unusual residues, and a real development family, passed with identical output at one and eight threads. The compiler warning check is clean.

Additional exact commands executed:

```
python3 align/boundary.py
python3 align/preflight.py
python3 align/stress.py 142 /tmp/align-stress-142.fasta
python3 align/stress.py check /tmp/align-stress-142.fasta /tmp/align-stress-142-final.afa
```

Local executables and bytecode caches were removed before submission; the benchmark rebuilds the executable with `build.sh`.
