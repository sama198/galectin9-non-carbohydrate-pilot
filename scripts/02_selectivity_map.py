#!/usr/bin/env python3
"""
STEP 2 - Selectivity map: galectin-9 versus galectin-1 and galectin-3.

The question
------------
The galectin binding site is highly conserved, which is why most published
inhibitors bind several galectins at once. To design a Gal-9-selective ligand
we need to know, residue by residue, exactly WHERE Gal-9 differs from its
relatives.

How it is answered
------------------
1. Every structure has a carbohydrate ligand occupying the canonical site.
   Protein residues within CUTOFF of that ligand define the pocket.
2. Each galectin is aligned in sequence against the Gal-9 N-CRD and the
   equivalent alpha carbons are superposed (iterative fit, discarding
   outliers). The final RMSD tells us whether the correspondence is reliable.
3. For every Gal-9 pocket residue we read off which residue occupies the
   equivalent position in the Gal-9 C-CRD, Gal-1 and Gal-3.

What it means
-------------
CONSERVED residues  -> they hold the sugar; touching them buys no selectivity.
DIVERGENT residues  -> the selectivity handle; this is where to design.

Output
------
results/tables/selectivity_map.csv
results/tables/superposition_quality.csv
"""

from __future__ import annotations

import csv
import pathlib
import warnings

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.Polypeptide import protein_letters_3to1

warnings.filterwarnings("ignore")

ROOT = pathlib.Path(__file__).resolve().parent.parent
STRUCTDIR = ROOT / "data" / "structures"
OUTDIR = ROOT / "results" / "tables"

# Protein-ligand distance that defines the pocket. 4.5 A captures hydrogen
# bonds and van der Waals contacts without dragging in the second shell.
CUTOFF = 4.5

# Salts, cryoprotectants and solvents: not the ligand.
IGNORED_HET = {
    "HOH", "GOL", "SO4", "EDO", "CL", "NA", "PO4", "ACT", "MG", "CA", "ZN",
    "TRS", "PEG", "MPD", "DMS", "IOD", "NO3", "K", "NI", "CD", "BR", "FMT",
    "CIT", "ACY", "TLA", "MES",
}

# pdb_id -> (label, protein chain)
SYSTEMS = {
    "2ZHN": ("Gal-9 N-CRD", "A"),
    "3NV3": ("Gal-9 C-CRD", "A"),
    "4Q27": ("Gal-1", "A"),
    "6G0V": ("Gal-3 CRD", "A"),
}
REFERENCE = "2ZHN"


def load_chain(pdb_id: str, chain_id: str):
    """Return (model, protein chain) for the first copy in the crystal."""
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(pdb_id, str(STRUCTDIR / f"{pdb_id}.cif"))
    model = next(iter(structure))
    return model, model[chain_id]


def ligand_atoms(model) -> list:
    """All atoms of hetero-residues that are genuine ligands."""
    atoms = []
    for chain in model:
        for residue in chain:
            if residue.id[0] == " ":
                continue
            if residue.resname.strip() in IGNORED_HET:
                continue
            atoms.extend(residue.get_atoms())
    return atoms


def pocket_residues(chain, ligand) -> dict[int, str]:
    """Chain residues with any atom within CUTOFF of the ligand."""
    ligand_coords = np.array([atom.coord for atom in ligand])
    pocket = {}
    for residue in chain:
        if residue.id[0] != " ":
            continue
        coords = np.array([atom.coord for atom in residue])
        distances = np.linalg.norm(coords[:, None, :] - ligand_coords[None, :, :], axis=-1)
        if distances.min() <= CUTOFF:
            pocket[residue.id[1]] = residue.resname.strip()
    return pocket


def sequence_of(chain) -> tuple[str, list[int]]:
    """One-letter sequence plus the residue numbers it corresponds to."""
    letters, numbers = [], []
    for residue in chain:
        if residue.id[0] != " " or "CA" not in residue:
            continue
        code = protein_letters_3to1.get(residue.resname.strip().capitalize())
        if code is None:
            code = protein_letters_3to1.get(residue.resname.strip())
        letters.append(code or "X")
        numbers.append(residue.id[1])
    return "".join(letters), numbers


def align_residue_numbers(ref_chain, other_chain) -> dict[int, int]:
    """Map reference residue number -> equivalent residue number in the other."""
    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    aligner.mode = "global"

    ref_seq, ref_nums = sequence_of(ref_chain)
    other_seq, other_nums = sequence_of(other_chain)
    alignment = aligner.align(ref_seq, other_seq)[0]

    mapping = {}
    for (ref_start, ref_end), (other_start, other_end) in zip(*alignment.aligned):
        for offset in range(ref_end - ref_start):
            mapping[ref_nums[ref_start + offset]] = other_nums[other_start + offset]
    return mapping


def superpose(ref_chain, other_chain, mapping) -> tuple[float, int]:
    """Superpose equivalent CA atoms, discarding outliers. Returns (RMSD, n)."""
    pairs = []
    for ref_num, other_num in mapping.items():
        try:
            pairs.append((ref_chain[ref_num]["CA"], other_chain[other_num]["CA"]))
        except KeyError:
            continue

    superimposer = Superimposer()
    for _ in range(4):
        fixed = [pair[0] for pair in pairs]
        moving = [pair[1] for pair in pairs]
        superimposer.set_atoms(fixed, moving)
        superimposer.apply([pair[1] for pair in pairs])
        deviations = np.array(
            [np.linalg.norm(f.coord - m.coord) for f, m in zip(fixed, moving)]
        )
        keep = deviations <= max(2.0, np.percentile(deviations, 90))
        if keep.all():
            break
        pairs = [pair for pair, good in zip(pairs, keep) if good]

    return float(superimposer.rms), len(pairs)


def main() -> int:
    OUTDIR.mkdir(parents=True, exist_ok=True)

    # --- pocket of the reference structure ------------------------------
    ref_label, ref_chain_id = SYSTEMS[REFERENCE]
    ref_model, ref_chain = load_chain(REFERENCE, ref_chain_id)
    ref_pocket = pocket_residues(ref_chain, ligand_atoms(ref_model))
    print(f"Reference {REFERENCE} ({ref_label})")
    print(f"  pocket residues within {CUTOFF} A of the ligand: {len(ref_pocket)}\n")

    # --- align and superpose the others ---------------------------------
    others, quality = {}, []
    for pdb_id, (label, chain_id) in SYSTEMS.items():
        if pdb_id == REFERENCE:
            continue
        _, chain = load_chain(pdb_id, chain_id)
        mapping = align_residue_numbers(ref_chain, chain)
        rmsd, n_atoms = superpose(ref_chain, chain, mapping)
        others[pdb_id] = (label, chain, mapping)
        quality.append(
            {"pdb_id": pdb_id, "label": label, "ca_rmsd_A": round(rmsd, 2), "n_ca": n_atoms}
        )
        print(f"  {label:14} vs {ref_label}:  RMSD {rmsd:.2f} A over {n_atoms} CA")

    # --- compare residue by residue --------------------------------------
    rows = []
    for number in sorted(ref_pocket):
        row = {
            "gal9_n_resnum": number,
            "gal9_n_residue": ref_pocket[number],
        }
        observed = [ref_pocket[number]]
        for pdb_id, (label, chain, mapping) in others.items():
            key = label.replace(" ", "_").replace("-", "").lower()
            equivalent = mapping.get(number)
            if equivalent is None or equivalent not in [r.id[1] for r in chain if r.id[0] == " "]:
                row[key] = "-"
                row[f"{key}_resnum"] = ""
                continue
            name = chain[equivalent].resname.strip()
            row[key] = name
            row[f"{key}_resnum"] = equivalent
            observed.append(name)

        # An alignment gap is not evidence of conservation: if the equivalent
        # residue is missing in any galectin the position is left unresolved
        # rather than counted as conserved.
        has_gap = len(observed) < len(SYSTEMS)
        identical = len(set(observed)) == 1
        if has_gap:
            row["status"] = "unresolved"
        else:
            row["status"] = "conserved" if identical else "DIVERGENT"
        rows.append(row)

    path = OUTDIR / "selectivity_map.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    quality_path = OUTDIR / "superposition_quality.csv"
    with quality_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(quality[0]))
        writer.writeheader()
        writer.writerows(quality)

    # --- console summary --------------------------------------------------
    divergent = [r for r in rows if r["status"] == "DIVERGENT"]
    conserved = [r for r in rows if r["status"] == "conserved"]
    print(f"\n{'Gal-9 N':>10}  {'Gal-9 C':>9} {'Gal-1':>7} {'Gal-3':>7}   status")
    print("-" * 58)
    for row in rows:
        tag = "<<<" if row["status"] == "DIVERGENT" else ""
        print(
            f"{row['gal9_n_residue']}{row['gal9_n_resnum']:<6}"
            f"{row.get('gal9_ccrd', '-'):>11}"
            f"{row.get('gal1', '-'):>8}"
            f"{row.get('gal3_crd', '-'):>8}   {row['status']:11}{tag}"
        )

    print(f"\n{len(rows)} pocket residues: {len(conserved)} conserved, "
          f"{len(divergent)} divergent, {len(rows) - len(conserved) - len(divergent)} unresolved")
    print(f"Tables in {path.relative_to(ROOT)} and {quality_path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
