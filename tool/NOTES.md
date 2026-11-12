# Gene caller

This is a self-training, sequence-only prokaryotic CDS predictor implemented in C++17. No sequences, genome-specific parameters, reference annotations, or pretrained gene models are included. Numeric choices were developed using the supplied mini set and synthetic/fragmented derivatives of that set. The program uses one CPU thread; the requested thread count is accepted but does not change that. No GPU is used and no network access is needed. There are no external research references.

## Algorithm

* FASTA sequences are read using the first whitespace-delimited header word, with both DNA strands considered. The program enumerates possible ATG, GTG, and TTG starts up to the first in-frame stop in each frame. ORFs shorter than 90 bases are omitted. Candidates with a 5-prime end cut by the contig are allowed, aligned to complete codons. ORFs continuing past a 3-prime contig end are included as competitors when genes are selected, but are not emitted as CDS rows.
* Three stop sets are considered: TAA/TAG/TGA, TAA/TAG, and TAA/TGA. Each set gets a greedy, largely nonoverlapping ORF coverage estimate. An alternative is selected when its coverage exceeds standard coverage by at least 3.5%, exceeds the other alternative by 3%, and either exceeds standard coverage by 10% or has a sufficiently high fraction of long ORFs spanning the reassigned codon. The spanning fraction threshold rises with GC to reduce false reassignment in high-GC DNA. Thus the program distinguishes the relevant stop sets, rather than distinguishing genetic codes 4 and 25, which have the same stops. This is a heuristic and rare reassigned codons can evade detection.
* For the chosen stop set, initial training uses long ORFs (at least 360 bases) selected longest-first with at most 45 bases of overlap. In-frame hexamer frequencies within those ORFs are compared with sixmer frequencies at every position on both strands of the input. The coding frequencies receive background-proportional pseudocounts. Contigs are grouped by GC in ten bins and training counts are smoothed between neighboring bins. This shares evidence across short contigs without requiring a single coding model for a mixed input. GC binning is approximate and cannot fully separate different organisms with similar GC.
* A candidate's score sums its in-frame hexamer log odds and a length term, a fixed per-gene penalty, and a start score. The start score favors ATG over GTG over TTG and gives a bonus to short AG-rich motifs in an upstream window. For inputs under 200 kb, which include the benchmark's individual phages, the coding-model contribution is downweighted and the length term is increased, reflecting less training data. For contigs of at most 1,500 bases an end-truncation bonus helps partial genes compete. These thresholds and weights are numerical heuristics, not organism-specific lookup tables.
* A weighted interval dynamic program selects candidates on each contig. It permits overlaps of up to 90 bases, with a per-base overlap cost, and prevents conflicting same-strand/frame candidates. This reduces shadow predictions while allowing the short overlaps common between neighboring genes. Deeply nested or heavily overlapping viral genes can be missed.

## Build and use

From the directory containing `genecaller/`:

```sh
genecaller/build.sh
genecaller/run.sh input.fna output.gff3 8
```

`build.sh` writes the executable inside `genecaller/`. If the executable is absent, `run.sh` invokes `build.sh` automatically. The build uses `g++ -O3 -std=c++17` and statically links the C++ and GCC runtime libraries.

## Development commands and results

The following commands were run from the workspace root. Outputs and temporary test-generation scripts were kept outside `genecaller/`.

```sh
genecaller/build.sh
for d in ../dev/mini/*; do
  i=${d##*/}
  mkdir -p "results/$i"
  genecaller/run.sh "$d/genome.fna" "results/$i/out.gff3" 8
done
python3 - <<'PY'
import sys
from pathlib import Path
sys.path.insert(0, '..')
import score
for i in ['i01', 'i02', 'i03', 'i04', 'i05']:
    print(i, score.score_one(Path('../dev/mini'), Path('results'),
                            Path('../dev/mini'), i))
PY
```

The final development F1 values were 0.981, 0.994, 0.979, 0.935, and 0.857, respectively. Start accuracies on matched complete genes were 0.909, 0.866, 0.905, 0.820, and 0.667. These are development results, not estimates on the hidden genomes.

Additional development commands generated random-orientation fragments from the supplied development genomes, tested simulated GC-rich sequences and mixed contig sets, and varied the abundance of internal TAG codons. All such sequences and their temporary annotations were generated locally from the development set or random sequence; they are not inputs to the delivered caller.

```sh
python3 fragment_std.py
python3 fragment_code4.py
python3 synthetic_highgc.py
python3 mixed_synthetic.py
python3 code_test.py
for grp in fragment-std fragment-code4 mixsim; do
  for d in "$grp"/*; do
    i=${d##*/}
    mkdir -p "$grp-results/$i"
    genecaller/run.sh "$d/genome.fna" "$grp-results/$i/out.gff3" 8
  done
done
/usr/bin/time -v genecaller/run.sh large.fna large.gff3 8
```

A 21.2 Mb test made by repeating the short-fragment development input took 1.81 seconds and about 120 MB peak RSS in this development environment; all 19,072 emitted rows were parseable and valid, with no repeated contig/strand/stop keys. Timings on the benchmark environment can differ.
