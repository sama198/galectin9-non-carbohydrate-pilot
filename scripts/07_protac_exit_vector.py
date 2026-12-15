#!/usr/bin/env python3
"""
STEP 7 - Where the linker attaches: exit-vector analysis.

The PROTAC problem
------------------
A PROTAC is a target ligand + a linker + an E3 ligase ligand. For it to work,
the linker has to leave the ligand TOWARDS SOLVENT. Attach it to an atom
buried against the protein and either the PROTAC does not bind, or it binds
worse than the ligand alone. Choosing the wrong attachment point is the most
common way to throw away months of synthesis.

How it is decided objectively
-----------------------------
1. Solvent-accessible surface area (SASA) is computed for every ligand atom
   TWICE: the ligand alone, and the ligand inside the complex. The ratio says
   what fraction of each atom stays exposed on binding.
2. For the exposed atoms, the vector from the ligand centroid out through that
   atom is traced, and we check there is room: walk along the vector and see
   whether it collides with the protein in the first few angstroms.
3. A good attachment point = still exposed + with a clear corridor ahead.

What this script does NOT do
----------------------------
It does not choose the E3 ligase or design the linker. It produces the list of
chemically defensible positions to attach one, which is the step before.

Output
------
results/tables/exit_vectors.csv
"""

from __future__ import annotations

import pathlib
import warnings

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser

warnings.filterwarnings("ignore")

ROOT = pathlib.Path(__file__).resolve().parent.parent
STRUCTDIR = ROOT / "data" / "structures"
TABLEDIR = ROOT / "results" / "tables"

PDB_ID = "2ZHN"
PROTEIN_CHAIN = "A"

CLEARANCE_STEPS = np.arange(1.5, 9.1, 0.5)  # A to walk along the vector
CLEARANCE_RADIUS = 2.6                       # A: counts as a protein clash
EXPOSURE_FLOOR = 0.25                        # minimum fraction of SASA retained
EPITOPE_CUTOFF = 4.5                         # A: atom counts as contacting
PROBE = 1.4                                  # A, water probe radius

VDW_RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}

IGNORED_HET = {
    "HOH", "GOL", "SO4", "EDO", "CL", "NA", "PO4", "ACT", "MG", "CA", "ZN",
    "TRS", "PEG", "MPD", "DMS", "IOD", "NO3", "K", "NI", "CD", "BR", "FMT",
    "CIT", "ACY", "TLA", "MES",
}


def load_complex():
    parser = MMCIFParser(QUIET=True)
    model = next(iter(parser.get_structure(PDB_ID, str(STRUCTDIR / f"{PDB_ID}.cif"))))

    protein, ligand = [], []
    for chain in model:
        for residue in chain:
            if residue.id[0] == " ":
                if chain.id == PROTEIN_CHAIN:
                    protein.extend(a for a in residue if a.element != "H")
            elif residue.resname.strip() not in IGNORED_HET:
                ligand.extend(
                    (a, residue.resname.strip(), residue.id[1])
                    for a in residue if a.element != "H"
                )
    return model, protein, ligand


def sphere_points(n: int) -> np.ndarray:
    """n points spread over the unit sphere (Fibonacci spiral)."""
    indices = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * indices / n)
    theta = np.pi * (1 + 5 ** 0.5) * indices
    return np.stack(
        [np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)],
        axis=-1,
    )


def sasa_per_atom(entity_atoms, n_points: int = 300) -> dict:
    """Per-atom SASA (Shrake-Rupley).

    A sphere of radius vdW + water probe is drawn around each atom and seeded
    with points. The fraction of points not falling inside any neighbour's
    sphere is the fraction of that atom accessible to water.
    """
    coords = np.array([atom.coord for atom in entity_atoms], dtype=float)
    radii = np.array(
        [VDW_RADII.get(atom.element, 1.70) + PROBE for atom in entity_atoms]
    )
    unit_sphere = sphere_points(n_points)

    result = {}
    for index, (centre, radius) in enumerate(zip(coords, radii)):
        # neighbours that could occlude this atom
        distances = np.linalg.norm(coords - centre, axis=1)
        neighbours = np.where((distances < radius + radii.max()) & (distances > 1e-6))[0]

        test_points = centre + unit_sphere * radius
        accessible = np.ones(len(test_points), dtype=bool)
        for other in neighbours:
            inside = (
                np.linalg.norm(test_points - coords[other], axis=1) < radii[other]
            )
            accessible &= ~inside
            if not accessible.any():
                break

        area = 4.0 * np.pi * radius ** 2
        result[id(entity_atoms[index])] = float(area * accessible.mean())
    return result


def main() -> int:
    TABLEDIR.mkdir(parents=True, exist_ok=True)
    model, protein_atoms, ligand_entries = load_complex()
    ligand_atoms = [entry[0] for entry in ligand_entries]

    if not ligand_atoms:
        print("No ligand in the structure.")
        return 1

    print(f"Complex {PDB_ID}: {len(protein_atoms)} protein atoms, "
          f"{len(ligand_atoms)} ligand atoms\n")

    free_sasa = sasa_per_atom(list(ligand_atoms))
    complex_sasa = sasa_per_atom(list(protein_atoms) + list(ligand_atoms))

    protein_coords = np.array([atom.coord for atom in protein_atoms])
    ligand_coords = np.array([atom.coord for atom in ligand_atoms])
    centroid = ligand_coords.mean(axis=0)

    rows = []
    for (atom, resname, resnum), coord in zip(ligand_entries, ligand_coords):
        free = free_sasa.get(id(atom), 0.0)
        bound = complex_sasa.get(id(atom), 0.0)
        exposure = bound / free if free > 0.1 else 0.0

        # exit vector: from the ligand centroid out through the atom
        direction = coord - centroid
        norm = np.linalg.norm(direction)
        if norm < 1e-6:
            continue
        direction = direction / norm

        # is there a clear corridor ahead?
        clearance = 0.0
        for step in CLEARANCE_STEPS:
            probe = coord + direction * step
            if np.linalg.norm(protein_coords - probe, axis=1).min() < CLEARANCE_RADIUS:
                break
            clearance = float(step)

        contact = float(np.linalg.norm(protein_coords - coord, axis=1).min())

        rows.append({
            "atom": atom.get_name(),
            "element": atom.element,
            "residue": f"{resname}{resnum}",
            "min_dist_protein_A": round(contact, 2),
            "in_epitope": "yes" if contact <= EPITOPE_CUTOFF else "no",
            "sasa_free_A2": round(free, 1),
            "sasa_bound_A2": round(bound, 1),
            "exposure_ratio": round(exposure, 2),
            "clearance_A": round(clearance, 1),
            "vector_x": round(float(direction[0]), 3),
            "vector_y": round(float(direction[1]), 3),
            "vector_z": round(float(direction[2]), 3),
        })

    data = pd.DataFrame(rows)
    data["anchor_score"] = (data["exposure_ratio"] * data["clearance_A"]).round(2)

    # A useful exit vector satisfies THREE things at once:
    #  (a) the atom touches the protein -> it is part of the binding epitope,
    #      so hanging the linker there does not waste the affinity-bearing part;
    #  (b) it stays solvent-exposed on binding -> the linker has a way out
    #      without displacing the ligand;
    #  (c) there is a clear corridor ahead -> the chain fits.
    # Without (a) the atom is in the tail that already sticks into solvent and
    # contributes nothing; in 2ZHN the ligand is a long hexasaccharide and half
    # the molecule falls into that case.
    data["suitable"] = np.where(
        (data["in_epitope"] == "yes")
        & (data["exposure_ratio"] >= EXPOSURE_FLOOR)
        & (data["clearance_A"] >= 6.0),
        "YES", "no")

    data["_rank_key"] = (data["suitable"] == "YES").astype(int)
    data = data.sort_values(["_rank_key", "anchor_score"], ascending=[False, False])
    data = data.drop(columns="_rank_key")

    path = TABLEDIR / "exit_vectors.csv"
    data.to_csv(path, index=False)

    suitable = data[data["suitable"] == "YES"]
    epitope = data[data["in_epitope"] == "yes"]
    buried = data[data["exposure_ratio"] < 0.05]

    print(f"{'atom':8}{'residue':10}{'d_prot':>8}{'expos.':>8}{'corridor':>10}"
          f"{'score':>8}  suitable")
    print("-" * 64)
    for _, row in data.head(12).iterrows():
        print(f"{row['atom']:8}{row['residue']:10}{row['min_dist_protein_A']:>8.2f}"
              f"{row['exposure_ratio']:>8.2f}{row['clearance_A']:>9.1f}A"
              f"{row['anchor_score']:>8.2f}  {row['suitable']}")

    print(f"\n{len(data)} ligand heavy atoms")
    print(f"  {len(epitope)} in contact with the protein (binding epitope)")
    print(f"  {len(suitable)} suitable for linker attachment "
          f"(in the epitope, exposure >= {EXPOSURE_FLOOR}, corridor >= 6 A)")
    print(f"  {len(buried)} fully buried against the protein: "
          f"attaching there would kill binding")
    print(f"\nTable -> {path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
