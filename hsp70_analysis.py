"""Sequence and structure comparison of HSP70 nucleotide-binding domains (NBDs).

Pipeline (matches the Materials & Methods of the manuscript):
  1. Download structures from the RCSB PDB with Biopython's PDBList.
  2. Select the stated chain and check its molecule name and organism in the PDB header.
  3. Keep standard residues that have a C-alpha atom; build the one-letter sequence.
  4. Align each target to the human reference (1S3X, chain A) with Biopython's
     PairwiseAligner: global mode, BLOSUM62, gap open -10, gap extend -0.5, free end gaps.
  5. Superimpose matched C-alpha atoms with Biopython's Superimposer (Kabsch algorithm),
     first over the whole NBD (global RMSD), then for each subdomain separately.
  6. For each target, also superimpose on subdomain IA only and score the other
     subdomains without refitting them.

Run from the repository root:  python src/hsp70_analysis.py
Outputs go to results/ (CSV tables and Figures 2-4).
"""
import csv
import os

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import PDBList, PDBParser, Superimposer

DATA_DIR = "data"
RESULTS_DIR = "results"

# (label, PDB ID, chain, expected organism)
REFERENCE = ("Human (reference)", "1S3X", "A", "homo sapiens")
TARGETS = [
    ("Human + Sse1 (same-sequence control)", "3D2F", "B", "homo sapiens"),
    ("Bovine Hsc70", "3HSC", "A", "bos taurus"),
    ("E. coli DnaK + GrpE", "1DKG", "D", "escherichia coli"),
]

# Subdomain residue ranges in human (1S3X) numbering, from Flaherty et al. 1990.
SUBDOMAINS = {
    "IA": [(1, 39), (116, 188), (361, 382)],
    "IB": [(40, 115)],
    "IIA": [(189, 228), (307, 360)],
    "IIB": [(229, 306)],
}

THRESHOLD = 2.5  # Angstrom, global RMSD cut-off used in the manuscript

AA = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


def fetch_structure(pdb_id):
    """Download a structure with PDBList and parse it."""
    os.makedirs(DATA_DIR, exist_ok=True)
    path = PDBList(verbose=False).retrieve_pdb_file(pdb_id, pdir=DATA_DIR, file_format="pdb")
    return PDBParser(QUIET=True).get_structure(pdb_id, path)


def describe_chain(structure, chain_id):
    """Return (molecule name, organism) for a chain from the PDB header."""
    compound = structure.header.get("compound", {})
    source = structure.header.get("source", {})
    for mol_id, entry in compound.items():
        chains = [c.strip() for c in entry.get("chain", "").split(",")]
        if chain_id.lower() in chains:
            organism = source.get(mol_id, {}).get("organism_scientific", "?")
            return entry.get("molecule", "?"), organism
    return "?", "?"


def check_chain(structure, pdb_id, chain_id, expected_organism):
    molecule, organism = describe_chain(structure, chain_id)
    print(f"  {pdb_id} chain {chain_id}: {molecule} | {organism}")
    if organism != "?" and expected_organism not in organism.lower():
        raise ValueError(
            f"{pdb_id} chain {chain_id} is from '{organism}', expected '{expected_organism}'"
        )
    if organism == "?":
        print("  WARNING: organism not found in the PDB header, check this chain by hand.")


def chain_residues(structure, chain_id):
    """Standard residues with a C-alpha atom: list of (residue number, letter, CA atom)."""
    residues = []
    for res in structure[0][chain_id]:
        if res.id[0] == " " and res.get_resname() in AA and "CA" in res:
            residues.append((res.id[1], AA[res.get_resname()], res["CA"]))
    return residues


def make_aligner():
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    aligner.target_end_gap_score = 0.0
    aligner.query_end_gap_score = 0.0
    return aligner


def aligned_pairs(aligner, ref_seq, tgt_seq):
    """Index pairs (reference, target) of aligned, non-gap positions."""
    alignment = aligner.align(ref_seq, tgt_seq)[0]
    pairs = []
    for (r0, r1), (t0, t1) in zip(*alignment.aligned):
        pairs.extend(zip(range(r0, r1), range(t0, t1)))
    return pairs


def xyz(atoms):
    return np.array([a.coord for a in atoms], dtype=float)


def rmsd(a, b):
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


def fit_atoms(ref_atoms, tgt_atoms):
    """Kabsch fit with Biopython's Superimposer; returns (RMSD, function that moves target coordinates)."""
    sup = Superimposer()
    sup.set_atoms(ref_atoms, tgt_atoms)
    rot, tran = sup.rotran
    return sup.rms, (lambda coords: np.dot(coords, rot) + tran)


def in_subdomain(resnum, name):
    return any(lo <= resnum <= hi for lo, hi in SUBDOMAINS[name])


def compare(ref_res, tgt_res, aligner):
    ref_seq = "".join(r[1] for r in ref_res)
    tgt_seq = "".join(r[1] for r in tgt_res)
    pairs = aligned_pairs(aligner, ref_seq, tgt_seq)
    identical = sum(ref_seq[i] == tgt_seq[j] for i, j in pairs)

    ref_atoms = [ref_res[i][2] for i, _ in pairs]
    tgt_atoms = [tgt_res[j][2] for _, j in pairs]
    resnums = np.array([ref_res[i][0] for i, _ in pairs])
    ref_xyz, tgt_xyz = xyz(ref_atoms), xyz(tgt_atoms)

    global_rmsd, move_global = fit_atoms(ref_atoms, tgt_atoms)

    masks = {n: np.array([in_subdomain(r, n) for r in resnums]) for n in SUBDOMAINS}
    own = {}
    for name, m in masks.items():
        sel_ref = [a for a, keep in zip(ref_atoms, m) if keep]
        sel_tgt = [a for a, keep in zip(tgt_atoms, m) if keep]
        own[name] = fit_atoms(sel_ref, sel_tgt)[0]

    # superimpose on IA only, then score every subdomain without refitting
    _, move_ia = fit_atoms(
        [a for a, k in zip(ref_atoms, masks["IA"]) if k],
        [a for a, k in zip(tgt_atoms, masks["IA"]) if k],
    )
    moved_ia = move_ia(tgt_xyz)
    after_ia = {n: rmsd(ref_xyz[m], moved_ia[m]) for n, m in masks.items()}

    return {
        "identity": 100.0 * identical / len(pairs),
        "pairs": len(pairs),
        "coverage": 100.0 * len(pairs) / len(ref_res),
        "global_rmsd": global_rmsd,
        "subdomain_rmsd": own,
        "after_ia_only": after_ia,
        "ref_xyz": ref_xyz,
        "tgt_global": move_global(tgt_xyz),
        "tgt_ia": moved_ia,
        "resnums": resnums,
    }


# ----------------------------------------------------------------- figures
COLOURS = {"IA": "#0072B2", "IB": "#E69F00", "IIA": "#009E73", "IIB": "#D55E00"}


def _subdomain_of(n):
    for name in SUBDOMAINS:
        if in_subdomain(n, name):
            return name


def _smooth(points, k=6):
    from scipy.interpolate import splev, splprep

    if len(points) < 4:
        return points
    y = points.copy()
    for _ in range(2):
        z = y.copy()
        z[1:-1] = (y[:-2] + 2 * y[1:-1] + y[2:]) / 4
        y = z
    tck, _u = splprep(y.T, s=0, k=3)
    return np.array(splev(np.linspace(0, 1, len(y) * k), tck)).T


def _draw_traces(ax, ref_xyz, tgt_xyz, resnums, view=(-70, 30)):
    labels = [_subdomain_of(n) for n in resnums]
    start = 0
    for i in range(1, len(ref_xyz) + 1):  # reference, grey, broken at gaps
        if i == len(ref_xyz) or resnums[i] - resnums[i - 1] > 1:
            ax.plot(*_smooth(ref_xyz[start:i]).T, color="#9a9a9a", lw=1.6, alpha=0.9)
            start = i
    start = 0
    for i in range(1, len(tgt_xyz) + 1):  # target, coloured by subdomain
        if i == len(tgt_xyz) or labels[i] != labels[start] or resnums[i] - resnums[i - 1] > 1:
            a = max(start - 1, 0) if resnums[start] - resnums[max(start - 1, 0)] == 1 else start
            b = min(i + 1, len(tgt_xyz)) if i < len(tgt_xyz) and resnums[i] - resnums[i - 1] == 1 else i
            ax.plot(*_smooth(tgt_xyz[a:b]).T, color=COLOURS[labels[start]], lw=2.0)
            start = i
    for name in SUBDOMAINS:
        c = tgt_xyz[np.array(labels) == name].mean(axis=0)
        ax.text(*c, name, color=COLOURS[name], fontsize=8, fontweight="bold", ha="center",
                va="center", bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75))
    ax.view_init(*view)
    ax.set_axis_off()
    both = np.vstack([ref_xyz, tgt_xyz])
    c = (both.max(0) + both.min(0)) / 2
    r = (both.max(0) - both.min(0)).max() / 2 * 0.88
    ax.set_xlim(c[0] - r, c[0] + r)
    ax.set_ylim(c[1] - r, c[1] + r)
    ax.set_zlim(c[2] - r, c[2] + r)
    ax.set_box_aspect((1, 1, 1))


def plot_figure2(res, path):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    fig = plt.figure(figsize=(7.5, 3.9), dpi=300)
    panels = [
        (res["tgt_global"], "A  Superposition on all matched C$\\alpha$ atoms"),
        (res["tgt_ia"], "B  Superposition on subdomain IA only"),
    ]
    for k, (tgt, title) in enumerate(panels):
        ax = fig.add_subplot(1, 2, k + 1, projection="3d")
        _draw_traces(ax, res["ref_xyz"], tgt, res["resnums"])
        ax.set_title(title, fontsize=8.5, pad=-2)
    a = res["after_ia_only"]
    fig.text(0.27, 0.07, f"Global RMSD = {res['global_rmsd']:.2f} Å", ha="center", fontsize=8)
    fig.text(0.73, 0.07, f"IB {a['IB']:.2f} Å | IIA {a['IIA']:.1f} Å | IIB {a['IIB']:.1f} Å",
             ha="center", fontsize=8)
    handles = [Line2D([0], [0], color="#9a9a9a", lw=2.4, label="1S3X (ADP-bound human NBD)")]
    handles += [Line2D([0], [0], color=COLOURS[n], lw=2.4, label=f"3D2F chain B, {n}") for n in SUBDOMAINS]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=6.6, frameon=False)
    fig.subplots_adjust(left=0, right=1, top=0.96, bottom=0.13, wspace=0)
    fig.savefig(path, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def plot_figure3(rows, path):
    import matplotlib.pyplot as plt

    labels = ["Global"] + list(SUBDOMAINS)
    palette = ["#444444"] + [COLOURS[n] for n in SUBDOMAINS]
    fig, ax = plt.subplots(figsize=(6.5, 4), dpi=300)
    width = 0.16
    for g, (label, r) in enumerate(rows):
        values = [r["global_rmsd"]] + [r["subdomain_rmsd"][n] for n in SUBDOMAINS]
        for k, v in enumerate(values):
            ax.bar(g + (k - 2) * width, v, width, color=palette[k], label=labels[k] if g == 0 else None)
    ax.axhline(THRESHOLD, ls="--", color="black", lw=1)
    ax.set_xticks(range(len(rows)))
    ax.set_xticklabels([label for label, _ in rows], fontsize=7)
    ax.set_ylabel("RMSD to human 1S3X (Å)")
    ax.legend(fontsize=7, frameon=False, ncol=5, loc="upper center")
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def plot_figure4(rows, path):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(5, 4), dpi=300)
    for k, (label, r) in enumerate(rows):
        control = k == 0
        ax.scatter(r["identity"], r["global_rmsd"], marker="D" if control else "o",
                   color="#CC0000" if control else "#444444", s=50, zorder=3)
        ax.annotate(label, (r["identity"], r["global_rmsd"]), fontsize=6.5,
                    xytext=(-6, 7), textcoords="offset points", ha="right")
    ax.axhline(THRESHOLD, ls="--", color="black", lw=1)
    ax.set_xlabel("Sequence identity to human NBD (%)")
    ax.set_ylabel("Global RMSD (Å)")
    ax.set_xlim(50, 102)
    ax.set_ylim(0, 4.5)
    fig.tight_layout()
    fig.savefig(path, facecolor="white")
    plt.close(fig)


# -------------------------------------------------------------------- main
def run_analysis():
    os.makedirs(RESULTS_DIR, exist_ok=True)
    aligner = make_aligner()

    print("Reference:")
    ref_label, ref_id, ref_chain, ref_org = REFERENCE
    ref_structure = fetch_structure(ref_id)
    check_chain(ref_structure, ref_id, ref_chain, ref_org)
    ref_res = chain_residues(ref_structure, ref_chain)
    print(f"  {len(ref_res)} residues with a C-alpha atom")

    rows = []
    for label, pdb_id, chain, organism in TARGETS:
        print(f"\n{label}:")
        structure = fetch_structure(pdb_id)
        check_chain(structure, pdb_id, chain, organism)
        res = compare(ref_res, chain_residues(structure, chain), aligner)
        rows.append((label, res))
        print(f"  identity {res['identity']:.2f}%  pairs {res['pairs']} ({res['coverage']:.1f}% of reference)")
        print(f"  global RMSD {res['global_rmsd']:.2f} A")
        print("  subdomain RMSD (own fit):  " +
              "  ".join(f"{n} {v:.2f}" for n, v in res["subdomain_rmsd"].items()))
        print("  after IA-only fit:         " +
              "  ".join(f"{n} {v:.2f}" for n, v in res["after_ia_only"].items()))

    with open(os.path.join(RESULTS_DIR, "table1.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["target", "pdb_id", "chain", "identity_pct", "matched_ca_pairs", "global_rmsd_A",
                    "IA_A", "IB_A", "IIA_A", "IIB_A"])
        for (label, pdb_id, chain, _), (_, r) in zip(TARGETS, rows):
            w.writerow([label, pdb_id, chain, f"{r['identity']:.2f}", r["pairs"], f"{r['global_rmsd']:.2f}"]
                       + [f"{r['subdomain_rmsd'][n]:.2f}" for n in SUBDOMAINS])

    plot_figure2(rows[0][1], os.path.join(RESULTS_DIR, "figure2_superposition.png"))
    plot_figure3(rows, os.path.join(RESULTS_DIR, "figure3_rmsd.png"))
    plot_figure4(rows, os.path.join(RESULTS_DIR, "figure4_identity_vs_rmsd.png"))
    print(f"\nTables and figures written to {RESULTS_DIR}/")


if __name__ == "__main__":
    run_analysis()
