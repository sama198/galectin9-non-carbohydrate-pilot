#!/usr/bin/env python3
"""
STEP 5 - Which galectin ligands are already known, and how many are NOT sugars.

Why this step
-------------
Before screening anything it is worth knowing what thirty years of work has
already found. Two reasons:

1. It frames the project. If 95% of known ligands are carbohydrates, then the
   DC2 project is not "another galectin project": it is going after the gap
   nobody has filled. That is an argument, not an opinion.
2. It provides a RETROSPECTIVE CONTROL. Ligands with measured affinity can be
   used later to check whether docking can tell them apart from inert
   molecules. Without that control, a ranked list of docking hits is worthless.

How a sugar is classified
-------------------------
We look for a pyranose or furanose ring: a 5- or 6-membered ring with exactly
one oxygen, the rest sp3 carbons, and at least two oxygen substituents on the
ring. It is an operational definition, stated here so anyone can argue with it.

Output
------
data/ligands/chembl_galectin_ligands.csv
"""

from __future__ import annotations

import csv
import json
import pathlib
import time
import urllib.parse
import urllib.request

from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors

RDLogger.DisableLog("rdApp.*")

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUTDIR = ROOT / "data" / "ligands"
BASE = "https://www.ebi.ac.uk/chembl/api/data"

TARGETS = {
    "CHEMBL5474": "Gal-9",
    "CHEMBL4915": "Gal-1",
    "CHEMBL4531": "Gal-3",
}

# Binding-affinity or potency measurements only.
ACCEPTED_TYPES = {"Kd", "Ki", "IC50", "EC50"}
PAGE_SIZE = 1000


def fetch_activities(target_id: str) -> list[dict]:
    """Download every activity for a target, paging through the API."""
    records, offset = [], 0
    while True:
        query = urllib.parse.urlencode({
            "target_chembl_id": target_id,
            "limit": PAGE_SIZE,
            "offset": offset,
            "format": "json",
        })
        with urllib.request.urlopen(f"{BASE}/activity?{query}", timeout=120) as response:
            payload = json.load(response)
        records.extend(payload["activities"])
        total = payload["page_meta"]["total_count"]
        offset += PAGE_SIZE
        if offset >= total:
            break
        time.sleep(0.2)
    return records


def is_sugar(molecule) -> bool:
    """True if the molecule contains a pyranose or furanose ring."""
    ring_info = molecule.GetRingInfo()
    for ring in ring_info.AtomRings():
        if len(ring) not in (5, 6):
            continue
        atoms = [molecule.GetAtomWithIdx(i) for i in ring]
        oxygens = [a for a in atoms if a.GetSymbol() == "O"]
        carbons = [a for a in atoms if a.GetSymbol() == "C"]
        if len(oxygens) != 1 or len(carbons) != len(ring) - 1:
            continue
        if any(atom.GetIsAromatic() for atom in atoms):
            continue
        if any(a.GetHybridization() != Chem.HybridizationType.SP3 for a in carbons):
            continue

        # oxygen substituents hanging off the ring (OH, OR, OAc...)
        exocyclic_oxygens = 0
        for atom in carbons:
            for neighbour in atom.GetNeighbors():
                if neighbour.GetIdx() in ring:
                    continue
                if neighbour.GetSymbol() == "O":
                    exocyclic_oxygens += 1
        if exocyclic_oxygens >= 2:
            return True
    return False


def to_pchembl(activity: dict) -> float | None:
    """Affinity on the p scale (pKd/pKi/pIC50). Higher = more potent."""
    value = activity.get("pchembl_value")
    if value:
        try:
            return float(value)
        except (TypeError, ValueError):
            return None
    return None


def main() -> int:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    rows, seen = [], set()

    for target_id, label in TARGETS.items():
        print(f"Downloading activities for {label} ({target_id})...", flush=True)
        activities = fetch_activities(target_id)
        kept = 0

        for activity in activities:
            if activity.get("standard_type") not in ACCEPTED_TYPES:
                continue
            smiles = activity.get("canonical_smiles")
            affinity = to_pchembl(activity)
            if not smiles or affinity is None:
                continue

            molecule = Chem.MolFromSmiles(smiles)
            if molecule is None:
                continue

            key = (activity["molecule_chembl_id"], label)
            if key in seen:
                continue
            seen.add(key)

            rows.append({
                "target": label,
                "molecule_chembl_id": activity["molecule_chembl_id"],
                "smiles": Chem.MolToSmiles(molecule),
                "activity_type": activity["standard_type"],
                "pchembl": round(affinity, 2),
                "mw": round(Descriptors.MolWt(molecule), 1),
                "clogp": round(Crippen.MolLogP(molecule), 2),
                "hbd": Descriptors.NumHDonors(molecule),
                "hba": Descriptors.NumHAcceptors(molecule),
                "tpsa": round(Descriptors.TPSA(molecule), 1),
                "rotb": Descriptors.NumRotatableBonds(molecule),
                "class": "carbohydrate" if is_sugar(molecule) else "NON-carbohydrate",
            })
            kept += 1

        print(f"  {len(activities)} activities -> {kept} with affinity and structure")

    path = OUTDIR / "chembl_galectin_ligands.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    # --- summary ---------------------------------------------------------
    print(f"\n{'target':8}{'total':>7}{'sugar':>8}{'NON-sugar':>11}{'% NON-sugar':>13}")
    print("-" * 48)
    for label in TARGETS.values():
        subset = [r for r in rows if r["target"] == label]
        if not subset:
            continue
        non_sugar = [r for r in subset if r["class"] == "NON-carbohydrate"]
        share = 100 * len(non_sugar) / len(subset)
        print(f"{label:8}{len(subset):>7}{len(subset) - len(non_sugar):>8}"
              f"{len(non_sugar):>11}{share:>12.1f}%")

    print(f"\nMost potent NON-carbohydrate ligands per target:")
    for label in TARGETS.values():
        subset = [r for r in rows
                  if r["target"] == label and r["class"] == "NON-carbohydrate"]
        subset.sort(key=lambda r: -r["pchembl"])
        print(f"\n  {label}:")
        if not subset:
            print("    none")
        for row in subset[:5]:
            print(f"    {row['molecule_chembl_id']:16} p{row['activity_type']}="
                  f"{row['pchembl']:<6} MW={row['mw']:<7} clogP={row['clogp']:<6}")

    print(f"\nTable -> {path.relative_to(ROOT)}  ({len(rows)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
