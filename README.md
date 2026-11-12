# Column Accord

Aligns protein families using residue-match posteriors, sparse consistency, and profile refinement.

| Fact | Value |
| --- | --- |
| Category | msa |
| Built by | GPT-6 Astra (max) |
| Source | C++, Python; 1311 lines of code |

Rank 3 of 26 in the msa Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 54.2 | 51.4 |
| Quality | 61.3 | 58.9 |
| Speed | 42.2 | 36.0 |

## How it works

![Column Accord, msa, 12 stages: Read and encode sequences; Choose sequence pairs; Anchor long sequence pairs; Compute match posteriors; Score sequence similarity; Weight sequences by branches; Propagate match support; Merge along the guide tree; Align profiles by global DP; Chain supported columns; Realign sequence splits; Write the aligned sequences](docs/flow.svg)

*Figure 1. How Column Accord works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*

Computes affine-gap alignment posteriors from an ensemble based on BLOSUM62, BLOSUM45, and Gonnet scores, with reduced computation for large inputs.
Sparse consistency combines direct pair evidence with evidence through other sequences before progressive profile alignment on an average-linkage guide.
Refinement runs up to 60 split-and-realign steps within the runtime budget, taking guide-tree splits first, then single-sequence splits, then seeded random partitions when steps remain.

## Design compared with established tools

![Column Accord ranks 3 of 26 in msa (Combined 54.2, SOTA baseline 51.4). It uses 10 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. Column Accord beside the established msa tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to Column Accord. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for msa.

### Run it on your own data

You need the protein sequences of one family as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `in.fasta` | The unaligned protein sequences of one family as FASTA text, not compressed. Each header line holds only the sequence name, and each name occurs once. |

The benchmark families held 4 to 142 sequences; larger families are untested.
If the headers of your sequences carry a description after the name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' family.fasta > in.fasta
```

Build the tool once:

```bash
(cd msa-column-accord/tool && bash build.sh)
```

Run the tool with three arguments: the input file, the output file and the number of threads.
Give both files with their full paths, as the benchmark did, because a tool may change its directory before it opens them.

```bash
bash msa-column-accord/tool/run.sh "$PWD/in.fasta" "$PWD/out.afa" 8
```

`out.afa` is the alignment as FASTA text: each input sequence under its name, with `-` for gaps, and all rows of the same length.
The order of the sequences can differ from the input, and the tool may change the case of the letters.
The tool aligns one family in one run; for several families, run it once for each file.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `b08ea3b562aafb58d8264ad1f30a2ccd90e53c373aacc9c8e6f73bdb0a5e61dd`.
Catalog key: `msa/agent/gpt-6-astra-max-cpu-20260909`.

Code overlap with established packages: 2.5%.


## License

See [LICENSE](LICENSE).
