#!/usr/bin/env python3
"""
STEP 5b - Build decoys that are actually presumed inactive.

Why this step exists
--------------------
The first version of the enrichment test (step 6) drew its decoys from the
ligands of Gal-1 and Gal-3, because they were already on disk. That fails the
definition of a decoy. Galectin ligands cross-react - that cross-reactivity is
the problem this project is about - so those molecules are known binders, and
an AUC computed against them measures nothing.

This script replaces them. Decoys are taken from the general ChEMBL library,
matched to each active on molecular weight and clogP, and filtered so that:

  - they have no recorded activity against Gal-1, Gal-3 or Gal-9 (checked
    against the activity endpoint, not only against our own table);
  - they are structurally unrelated to the actives (Morgan Tanimoto < 0.4);
  - they are small molecules with a parsable structure.

What a decoy still is not
-------------------------
"No measured activity" is not "inactive": nobody has tested most of these
compounds against a galectin. That is the standard assumption behind every
enrichment test and it is an assumption, not a fact.

One real caveat is reported rather than filtered away: the actives are all
carbohydrates, so if the decoy set contains few sugars, part of any
discrimination the docking shows may be the scoring function separating
chemotypes rather than recognising binders. The composition is printed and
stored so the enrichment result can be read with that in mind.

Output
------
data/ligands/chembl_decoys.csv
"""

from __future__ import annotations

import csv
import json
import pathlib
import random
import sys
import time
import urllib.parse
import urllib.request

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, DataStructs

RDLogger.DisableLog("rdApp.*")

ROOT = pathlib.Path(__file__).resolve().parent.parent
LIGDIR = ROOT / "data" / "ligands"
BASE = "https://www.ebi.ac.uk/chembl/api/data"

GALECTIN_TARGETS = ["CHEMBL5474", "CHEMBL4915", "CHEMBL4531"]  # Gal-9, Gal-1, Gal-3

N_ACTIVES = 20              # must match step 6
DECOYS_PER_ACTIVE = 3
MW_WINDOW = 60.0            # Da, around each active
CLOGP_WINDOW = 1.5
MAX_TANIMOTO = 0.40         # above this a "decoy" looks like the active
CANDIDATES_PER_QUERY = 200
SEED = 42


def get(path: str, params: dict) -> dict:
    """One GET against the ChEMBL API, as JSON."""
    query = urllib.parse.urlencode({**params, "format": "json"})
    with urllib.request.urlopen(f"{BASE}/{path}?{query}", timeout=120) as response:
        return json.load(response)


def fetch_candidates(mw: float, clogp: float) -> list[dict]:
    """Molecules in the general library near this weight and lipophilicity."""
    payload = get("molecule", {
        "molecule_properties__full_mwt__gte": round(mw - MW_WINDOW, 1),
        "molecule_properties__full_mwt__lte": round(mw + MW_WINDOW, 1),
        "molecule_properties__alogp__gte": round(clogp - CLOGP_WINDOW, 2),
        "molecule_properties__alogp__lte": round(clogp + CLOGP_WINDOW, 2),
        "molecule_type": "Small molecule",
        "limit": CANDIDATES_PER_QUERY,
    })
    return payload.get("molecules", [])


def has_galectin_activity(chembl_ids: list[str]) -> set[str]:
    """Which of these molecules have ANY recorded activity on a galectin."""
    found: set[str] = set()
    for start in range(0, len(chembl_ids), 20):
        chunk = chembl_ids[start:start + 20]
        payload = get("activity", {
            "molecule_chembl_id__in": ",".join(chunk),
            "target_chembl_id__in": ",".join(GALECTIN_TARGETS),
            "limit": 1000,
        })
        for activity in payload.get("activities", []):
            found.add(activity["molecule_chembl_id"])
        time.sleep(0.2)
    return found


def is_sugar(molecule) -> bool:
    """Pyranose or furanose ring. Same operational definition as step 5."""
    for ring in molecule.GetRingInfo().AtomRings():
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
        exocyclic = sum(1 for atom in carbons for neighbour in atom.GetNeighbors()
                        if neighbour.GetIdx() not in ring and neighbour.GetSymbol() == "O")
        if exocyclic >= 2:
            return True
    return False


def fingerprint(molecule):
    return AllChem.GetMorganFingerprintAsBitVect(molecule, 2, nBits=2048)


def main() -> int:
    table = LIGDIR / "chembl_galectin_ligands.csv"
    if not table.exists():
        print(f"missing {table} - run 05_chembl_ligands.py first")
        return 1

    with table.open() as handle:
        ligands = list(csv.DictReader(handle))

    # The actives: exactly the selection step 6 docks.
    gal9 = [row for row in ligands if row["target"] == "Gal-9" and row["pchembl"]]
    seen_smiles, actives = set(), []
    for row in sorted(gal9, key=lambda r: float(r["pchembl"]), reverse=True):
        if row["smiles"] in seen_smiles:
            continue
        seen_smiles.add(row["smiles"])
        actives.append(row)
        if len(actives) == N_ACTIVES:
            break

    # Everything with a measured galectin affinity is off limits as a decoy.
    known_ids = {row["molecule_chembl_id"] for row in ligands}
    known_inchikeys = set()
    active_fingerprints = []
    for row in actives:
        molecule = Chem.MolFromSmiles(row["smiles"])
        if molecule:
            active_fingerprints.append(fingerprint(molecule))
    for row in ligands:
        molecule = Chem.MolFromSmiles(row["smiles"])
        if molecule:
            known_inchikeys.add(Chem.MolToInchiKey(molecule))

    print(f"actives: {len(actives)}  "
          f"MW {min(float(r['mw']) for r in actives):.0f}"
          f"-{max(float(r['mw']) for r in actives):.0f}  "
          f"known galectin binders excluded: {len(known_ids)}")

    rng = random.Random(SEED)
    chosen: list[dict] = []
    used_inchikeys: set[str] = set()

    for index, active in enumerate(actives, start=1):
        mw, clogp = float(active["mw"]), float(active["clogp"])
        try:
            candidates = fetch_candidates(mw, clogp)
        except Exception as error:                      # network, mostly
            print(f"  [{index:2d}] query failed: {error}")
            continue

        viable = []
        for candidate in candidates:
            structures = candidate.get("molecule_structures") or {}
            smiles = structures.get("canonical_smiles")
            chembl_id = candidate["molecule_chembl_id"]
            if not smiles or chembl_id in known_ids:
                continue
            molecule = Chem.MolFromSmiles(smiles)
            if molecule is None:
                continue
            inchikey = Chem.MolToInchiKey(molecule)
            if inchikey in known_inchikeys or inchikey in used_inchikeys:
                continue
            similarity = max((DataStructs.TanimotoSimilarity(fingerprint(molecule), fp)
                              for fp in active_fingerprints), default=0.0)
            if similarity >= MAX_TANIMOTO:
                continue
            viable.append((chembl_id, smiles, molecule, inchikey, similarity))

        rng.shuffle(viable)
        take = viable[:DECOYS_PER_ACTIVE * 2]           # spare room for the API check
        if not take:
            print(f"  [{index:2d}] no candidate passed the filters")
            continue

        try:
            tested = has_galectin_activity([item[0] for item in take])
        except Exception as error:
            print(f"  [{index:2d}] activity check failed: {error}")
            tested = set()
        take = [item for item in take if item[0] not in tested][:DECOYS_PER_ACTIVE]

        for chembl_id, smiles, molecule, inchikey, similarity in take:
            used_inchikeys.add(inchikey)
            chosen.append({
                "molecule_chembl_id": chembl_id,
                "smiles": smiles,
                "mw": round(Descriptors.MolWt(molecule), 1),
                "clogp": round(Crippen.MolLogP(molecule), 2),
                "class": "carbohydrate" if is_sugar(molecule) else "NON-carbohydrate",
                "max_tanimoto_to_active": round(similarity, 3),
                "matched_active": active["molecule_chembl_id"],
                "source": "general ChEMBL library, no recorded galectin activity",
            })
        print(f"  [{index:2d}] {active['molecule_chembl_id']}  MW {mw:6.1f}  "
              f"-> {len(take)} decoys")
        time.sleep(0.2)

    if not chosen:
        print("no decoys collected")
        return 1

    LIGDIR.mkdir(parents=True, exist_ok=True)
    output = LIGDIR / "chembl_decoys.csv"
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(chosen[0]))
        writer.writeheader()
        writer.writerows(chosen)

    sugars = sum(1 for row in chosen if row["class"] == "carbohydrate")
    print(f"\n{len(chosen)} decoys -> {output.relative_to(ROOT)}")
    print(f"  carbohydrates among them: {sugars}/{len(chosen)}")
    print(f"  max Tanimoto to any active: "
          f"{max(row['max_tanimoto_to_active'] for row in chosen):.2f}")
    if sugars < 0.2 * len(chosen):
        print("  NOTE: the actives are all sugars and these decoys are mostly not.")
        print("  Part of any enrichment may be chemotype separation rather than")
        print("  binding. Read the AUC with that in mind.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
