#!/usr/bin/env python3
"""
STEP 3 - Pocket detection: finding somewhere to bind beyond the sugar site.

The problem
-----------
The canonical galectin site is shallow, polar and open to solvent: a poor site
for a drug. A non-carbohydrate ligand needs additional surface to gain affinity
on. This script looks for that surface objectively rather than by eye.

The method (LIGSITE)
--------------------
1. Wrap the protein in a regular grid.
2. Label each grid node PROTEIN (it clashes with an atom) or FREE (solvent
   fits there).
3. For each FREE node, cast rays along 7 directions and count how often the
   ray leaves protein, crosses empty space and enters protein again. That
   event is called a PSP (protein-solvent-protein) event.
   A node in open field has a low PSP count. A node sunk into a cleft is
   surrounded by protein and has a high one.
4. Cluster the high-PSP nodes: each cluster is a pocket.
5. Measure each pocket's volume, its lining residues, their hydrophobicity,
   and its distance to the crystallised sugar.

What we are looking for
-----------------------
The cluster containing the sugar is the canonical site. The interesting ones
are its NEIGHBOURS: a lipophilic pocket adjacent to the canonical site is
where a non-carbohydrate ligand should be extended.

Output
------
results/tables/pockets_<PDB>.csv     one cluster per row
results/figures/pockets_<PDB>.pdb    pocket points, open in PyMOL/Mol*
"""

from __future__ import annotations

import csv
import pathlib
import warnings
from collections import deque

import numpy as np
from Bio.PDB import MMCIFParser

warnings.filterwarnings("ignore")

ROOT = pathlib.Path(__file__).resolve().parent.parent
STRUCTDIR = ROOT / "data" / "structures"
TABLEDIR = ROOT / "results" / "tables"
FIGDIR = ROOT / "results" / "figures"

GRID_SPACING = 0.8      # A, grid resolution
PROBE_RADIUS = 0.7      # A. With probe 0 the gaps between neighbouring atoms
                        # count as free space and the whole surface shell
                        # becomes connected (percolation: a single "pocket"
                        # wrapping the protein). With the full water probe
                        # (1.4 A) the shallow galectin groove is filled in and
                        # the site disappears. 0.7 A is the compromise.
PSP_THRESHOLD = 3       # out of 7 directions; higher = more buried.
                        # The galectin site is an open groove, not a closed
                        # cavity: at 5 nothing is detected at all.
#
# HOW probe and threshold WERE CHOSEN: not by eye. The probe x threshold grid
# was scanned and the combination kept is the one that RECOVERS THE KNOWN SITE,
# i.e. produces a cluster overlapping the crystallised sugar (distance < 1 A)
# without the points percolating across the whole surface.
# That scan is reproduced by scripts/03b_parameter_scan.py.
MIN_CLUSTER_POINTS = 25 # discard tiny voids that are just noise
LINING_CUTOFF = 5.0     # A, a residue counts as lining the pocket
MAX_RAY_DISTANCE = 9.0  # A. Classic LIGSITE casts the ray to the edge of the
                        # grid, and then ANY node in the surface shell has
                        # protein "on the other side" of the domain: nodes
                        # percolate and a single cluster wraps the protein.
                        # Capping the ray at pocket scale (~9 A) means only
                        # locally enclosed nodes count.

VDW_RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "H": 1.09}

# Kyte-Doolittle hydrophobicity scale: positive = hydrophobic.
KYTE_DOOLITTLE = {
    "ALA": 1.8, "ARG": -4.5, "ASN": -3.5, "ASP": -3.5, "CYS": 2.5,
    "GLN": -3.5, "GLU": -3.5, "GLY": -0.4, "HIS": -3.2, "ILE": 4.5,
    "LEU": 3.8, "LYS": -3.9, "MET": 1.9, "PHE": 2.8, "PRO": -1.6,
    "SER": -0.8, "THR": -0.7, "TRP": -0.9, "TYR": -1.3, "VAL": 4.2,
}

IGNORED_HET = {
    "HOH", "GOL", "SO4", "EDO", "CL", "NA", "PO4", "ACT", "MG", "CA", "ZN",
    "TRS", "PEG", "MPD", "DMS", "IOD", "NO3", "K", "NI", "CD", "BR", "FMT",
    "CIT", "ACY", "TLA", "MES",
}

SYSTEMS = {"2ZHN": ("Gal-9 N-CRD", "A"), "3NV3": ("Gal-9 C-CRD", "A")}

# The 7 LIGSITE directions: 3 axes + 4 cube diagonals.
DIRECTIONS = np.array(
    [[1, 0, 0], [0, 1, 0], [0, 0, 1],
     [1, 1, 1], [1, 1, -1], [1, -1, 1], [-1, 1, 1]]
)


def load(pdb_id: str, chain_id: str):
    parser = MMCIFParser(QUIET=True)
    model = next(iter(parser.get_structure(pdb_id, str(STRUCTDIR / f"{pdb_id}.cif"))))

    protein, ligand = [], []
    for chain in model:
        for residue in chain:
            if residue.id[0] == " ":
                if chain.id != chain_id:
                    continue
                for atom in residue:
                    if atom.element == "H":
                        continue
                    protein.append((atom.coord, atom.element, residue.resname.strip(), residue.id[1]))
            elif residue.resname.strip() not in IGNORED_HET:
                ligand.extend(atom.coord for atom in residue)
    return protein, np.array(ligand) if ligand else None


def build_occupancy(coords, elements, origin, shape):
    """Mark True on grid nodes that fall inside an atom."""
    grid = np.zeros(shape, dtype=bool)
    for coord, element in zip(coords, elements):
        radius = VDW_RADII.get(element, 1.70) + PROBE_RADIUS
        reach = int(np.ceil(radius / GRID_SPACING))
        center = np.round((coord - origin) / GRID_SPACING).astype(int)

        lo = np.maximum(center - reach, 0)
        hi = np.minimum(center + reach + 1, shape)
        if np.any(lo >= hi):
            continue

        axes = [np.arange(lo[i], hi[i]) * GRID_SPACING + origin[i] for i in range(3)]
        mesh = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1)
        inside = np.linalg.norm(mesh - coord, axis=-1) <= radius
        grid[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]] |= inside
    return grid


def count_psp(occupancy):
    """For each free node, how many of the 7 directions enclose it.

    Only MAX_RAY_DISTANCE is examined in each sense: we care about being
    enclosed by the walls of a cleft, not by the far side of the protein.
    """
    psp = np.zeros(occupancy.shape, dtype=np.int8)
    for direction in DIRECTIONS:
        step_length = GRID_SPACING * np.linalg.norm(direction)
        steps = int(MAX_RAY_DISTANCE / step_length)

        before = np.zeros(occupancy.shape, dtype=bool)
        after = np.zeros(occupancy.shape, dtype=bool)

        scan = occupancy.copy()
        for _ in range(steps):
            scan = shift(scan, direction)
            before |= scan

        scan = occupancy.copy()
        for _ in range(steps):
            scan = shift(scan, -direction)
            after |= scan

        psp += (before & after & ~occupancy).astype(np.int8)
    return psp


def shift(array, direction):
    """Shift the array one step along 'direction', padding with False."""
    result = array
    for axis, step in enumerate(direction):
        if step == 0:
            continue
        result = np.roll(result, step, axis=axis)
        index = [slice(None)] * 3
        index[axis] = 0 if step > 0 else -1
        result[tuple(index)] = False
    return result


def cluster(mask):
    """Connected components by 6-face adjacency (iterative BFS)."""
    labels = np.zeros(mask.shape, dtype=np.int32)
    current = 0
    neighbours = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]

    for seed in zip(*np.nonzero(mask)):
        if labels[seed]:
            continue
        current += 1
        queue = deque([seed])
        labels[seed] = current
        while queue:
            x, y, z = queue.popleft()
            for dx, dy, dz in neighbours:
                nxt = (x + dx, y + dy, z + dz)
                if not all(0 <= nxt[i] < mask.shape[i] for i in range(3)):
                    continue
                if mask[nxt] and not labels[nxt]:
                    labels[nxt] = current
                    queue.append(nxt)
    return labels, current


def analyse(pdb_id: str, label: str, chain_id: str) -> list[dict]:
    atoms, ligand = load(pdb_id, chain_id)
    coords = np.array([a[0] for a in atoms])
    elements = [a[1] for a in atoms]

    margin = 6.0
    origin = coords.min(axis=0) - margin
    extent = coords.max(axis=0) + margin - origin
    shape = tuple(int(np.ceil(e / GRID_SPACING)) + 1 for e in extent)

    print(f"\n=== {pdb_id} ({label}) ===")
    print(f"  grid {shape[0]}x{shape[1]}x{shape[2]} at {GRID_SPACING} A "
          f"({np.prod(shape) / 1e6:.2f}M nodes)")

    occupancy = build_occupancy(coords, elements, origin, shape)
    psp = count_psp(occupancy)
    pocket_mask = psp >= PSP_THRESHOLD
    print(f"  free nodes with PSP >= {PSP_THRESHOLD}: {int(pocket_mask.sum())}")

    labels, n_clusters = cluster(pocket_mask)
    voxel_volume = GRID_SPACING ** 3

    rows, pdb_lines, serial = [], [], 1
    for index in range(1, n_clusters + 1):
        nodes = np.argwhere(labels == index)
        if len(nodes) < MIN_CLUSTER_POINTS:
            continue
        points = nodes * GRID_SPACING + origin

        # residues lining the pocket
        distances = np.linalg.norm(coords[:, None, :] - points[None, :, :], axis=-1)
        near = distances.min(axis=1) <= LINING_CUTOFF
        lining = {}
        for keep, atom in zip(near, atoms):
            if keep:
                lining[(atom[3], atom[2])] = True
        lining_list = sorted(lining, key=lambda item: item[0])
        hydrophobicity = (
            float(np.mean([KYTE_DOOLITTLE.get(name, 0.0) for _, name in lining_list]))
            if lining_list else 0.0
        )

        ligand_distance = (
            float(np.linalg.norm(points[:, None, :] - ligand[None, :, :], axis=-1).min())
            if ligand is not None else float("nan")
        )

        rows.append({
            "pdb_id": pdb_id,
            "pocket_id": len(rows) + 1,
            "volume_A3": round(len(nodes) * voxel_volume, 1),
            "n_points": len(nodes),
            "mean_hydrophobicity_KD": round(hydrophobicity, 2),
            "dist_to_sugar_A": round(ligand_distance, 2),
            "site": "CANONICAL (contains the sugar)" if ligand_distance < 2.0
                    else ("adjacent" if ligand_distance < 8.0 else "distant"),
            "n_lining_residues": len(lining_list),
            "lining_residues": " ".join(f"{name}{num}" for num, name in lining_list),
        })

        for point in points:
            pdb_lines.append(
                f"HETATM{serial:5d}  O   PKT {chr(64 + (len(rows) % 26) or 90)}"
                f"{len(rows):4d}    {point[0]:8.3f}{point[1]:8.3f}{point[2]:8.3f}"
                f"  1.00{len(nodes) * voxel_volume:6.1f}           O"
            )
            serial += 1

    rows.sort(key=lambda r: -r["volume_A3"])
    for rank, row in enumerate(rows, start=1):
        row["pocket_id"] = rank

    FIGDIR.mkdir(parents=True, exist_ok=True)
    (FIGDIR / f"pockets_{pdb_id}.pdb").write_text("\n".join(pdb_lines) + "\nEND\n")

    print(f"  {'id':>3} {'vol(A3)':>9} {'hydroph':>9} {'d_sugar':>9}  site")
    for row in rows[:8]:
        print(f"  {row['pocket_id']:>3} {row['volume_A3']:>9.1f} "
              f"{row['mean_hydrophobicity_KD']:>9.2f} {row['dist_to_sugar_A']:>9.2f}  {row['site']}")
    return rows


def main() -> int:
    TABLEDIR.mkdir(parents=True, exist_ok=True)
    for pdb_id, (label, chain_id) in SYSTEMS.items():
        rows = analyse(pdb_id, label, chain_id)
        if not rows:
            print(f"  WARNING: no pocket detected in {pdb_id}; "
                  f"lower PSP_THRESHOLD or MIN_CLUSTER_POINTS")
            continue
        path = TABLEDIR / f"pockets_{pdb_id}.csv"
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        print(f"  table -> {path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
