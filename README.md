# HSP70 structural conservation pipeline

Code for the manuscript *Conformational change can outweigh sequence divergence in the HSP70
nucleotide-binding domain* (Sharma and Mululu-Owuor, in preparation for the Journal of Emerging
Investigators).

The pipeline compares the nucleotide-binding domain (NBD) of human HSP70 (PDB 1S3X, chain A) with
three other structures, using sequence alignment and Cα superposition:

| Target | PDB ID, chain | What it is |
| :--- | :--- | :--- |
| Same-sequence control | 3D2F, B | Human HSP70 NBD bound to the yeast exchange factor Sse1 |
| Bovine | 3HSC, A | Bovine Hsc70 NBD |
| *E. coli* | 1DKG, D | DnaK NBD bound to GrpE |

## What it does

1. Downloads each structure from the RCSB PDB with Biopython `PDBList`.
2. Selects the stated chain and checks its molecule name and organism in the PDB header.
3. Keeps standard residues with a Cα atom and builds the one-letter sequence.
4. Aligns each target to the human reference with `PairwiseAligner`: global mode, BLOSUM62,
   gap open −10, gap extend −0.5, end gaps ignored.
5. Superimposes matched Cα atoms with `Superimposer` (Kabsch algorithm): once over the whole
   domain (global RMSD) and once per subdomain (IA, IB, IIA, IIB, human numbering).
6. Superimposes on subdomain IA only and scores the other subdomains without refitting them.
7. Writes `results/table1.csv` and Figures 2–4 as PNG files.

## Expected results

| Target | Sequence identity (%) | Matched Cα pairs | Global RMSD (Å) |
| :--- | :--- | :--- | :--- |
| 3D2F, chain B | 99.74 | 379 | 3.97 |
| 3HSC, chain A | 88.42 | 380 | 0.43 |
| 1DKG, chain D | 55.80 | 362 | 2.68 |

For the control, subdomain RMSDs are 0.38 Å (IA), 0.21 Å (IB), 0.97 Å (IIA) and 0.48 Å (IIB).
After superimposing on IA only they are 0.64 Å (IB), 2.3 Å (IIA) and 12.0 Å (IIB).

## Running it

Versions used for the manuscript: Python 3.14.7, Biopython 1.88.

```bash
git clone https://github.com/atharv-sharma-bio/hsp70-structural-conservation.git
cd hsp70-structural-conservation
pip install -r requirements.txt
python src/hsp70_analysis.py
```

The script needs an internet connection the first time, to download the structures into `data/`.
Output goes to `results/`.

## Licence

MIT, see `LICENSE`.
