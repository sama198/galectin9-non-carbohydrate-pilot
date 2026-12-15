#!/usr/bin/env python3
"""
STEP 6 - Validate the docking BEFORE believing any hit.

The rule
--------
A list of compounds ranked by docking score means nothing until the protocol
is shown to work ON THIS TARGET. The galectin site is shallow, polar and open
to solvent: exactly the case where scoring functions fail. So it has to be
measured, not assumed.

Two tests
---------
TEST 1 - Redocking. Take the ligand out of the crystal, dock it back in, and
    compare with where it actually sat. An RMSD below 2 A means the protocol
    can at least place a known ligand correctly.

    Three systems are used, on purpose. 2ZHN carries a hexasaccharide with
    around twenty rotatable bonds, which is a brutal case for any docking
    program; judging the method on that alone would be unfair. 3LSE and 3NV2
    carry disaccharides, which is the realistic size for a starting ligand.

TEST 2 - Enrichment. Mix Gal-9 ligands with measured affinity (actives, from
    ChEMBL) with property-matched but structurally unrelated decoys. Dock them
    all blind and check whether the actives rise to the top. If they do not,
    docking does not discriminate on this target, and that has to be said.

A trap worth knowing about
--------------------------
Open Babel adds hydrogens when it builds the PDBQT, so the docked poses come
back with more atoms than the crystal reference. Comparing those two files
directly makes obrms match the wrong atoms and return a meaningless RMSD that
looks like a catastrophic docking failure. Both sides are stripped of
hydrogens before any RMSD is computed.

Output
------
results/docking/*.pdbqt
results/tables/redocking.csv
results/tables/enrichment.csv
"""

from __future__ import annotations

import csv
import os
import pathlib
import subprocess
import warnings

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, PDBIO, Select
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors

RDLogger.DisableLog("rdApp.*")
warnings.filterwarnings("ignore")

ROOT = pathlib.Path(__file__).resolve().parent.parent
TOOLS = ROOT / ".tools" / "env" / "bin"
SMINA = TOOLS / "smina"
OBABEL = TOOLS / "obabel"
OBRMS = TOOLS / "obrms"

STRUCTDIR = ROOT / "data" / "structures"
LIGDIR = ROOT / "data" / "ligands"
TABLEDIR = ROOT / "results" / "tables"
WORK = ROOT / "results" / "docking"

# pdb_id -> (label, protein chain, what the ligand is)
REDOCK_SYSTEMS = {
    "2ZHN": ("Gal-9 N-CRD", "A", "hexasaccharide (hard case, ~20 rotatable bonds)"),
    "3LSE": ("Gal-9 N-CRD", "A", "lactose (realistic size)"),
    "3NV2": ("Gal-9 C-CRD", "A", "LacNAc (realistic size, other domain)"),
}
SCREEN_RECEPTOR = "2ZHN"

EXHAUSTIVENESS_REDOCK = 16
EXHAUSTIVENESS_SCREEN = 8   # lower: there are dozens of molecules
SEED = 42
AUTOBOX_PAD = 5.0           # A around the crystallographic ligand
N_ACTIVES = 20              # Gal-9 actives to test
DECOYS_PER_ACTIVE = 4
CPUS = max(1, (os.cpu_count() or 4))
RMSD_PASS = 2.0             # A, the usual threshold for "reproduces the crystal"

IGNORED_HET = {
    "HOH", "GOL", "SO4", "EDO", "CL", "NA", "PO4", "ACT", "MG", "CA", "ZN",
    "TRS", "PEG", "MPD", "DMS", "IOD", "NO3", "K", "NI", "CD", "BR", "FMT",
    "CIT", "ACY", "TLA", "MES",
}


class ProteinOnly(Select):
    def __init__(self, chain_id):
        self.chain_id = chain_id

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        return residue.id[0] == " "


class LigandOnly(Select):
    """Only the chosen ligand chain.

    NOTE: 2ZHN also contains RPN1168, a crystallisation additive sitting ~14 A
    from the protein. Writing it into the same file makes the "crystal ligand"
    two disconnected molecules, stretches the search box to cover both, and
    produces a nonsensical redocking RMSD that looks like a docking failure
    when it is really a preparation failure.
    """

    def __init__(self, chain_id):
        self.chain_id = chain_id

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        return residue.id[0] != " " and residue.resname.strip() not in IGNORED_HET

    def accept_atom(self, atom):
        return atom.element != "H"


def run(command: list, **kwargs) -> subprocess.CompletedProcess:
    return subprocess.run([str(c) for c in command], capture_output=True,
                          text=True, check=False, **kwargs)


def pick_ligand_chain(model, protein_chain_id: str) -> str:
    """Pick the ligand chain: the one touching the protein with most atoms."""
    protein = np.array([
        atom.coord for residue in model[protein_chain_id]
        if residue.id[0] == " " for atom in residue if atom.element != "H"
    ])

    best, best_size = None, -1
    for chain in model:
        atoms = [
            atom for residue in chain
            if residue.id[0] != " " and residue.resname.strip() not in IGNORED_HET
            for atom in residue if atom.element != "H"
        ]
        if not atoms:
            continue
        coords = np.array([atom.coord for atom in atoms])
        contact = np.linalg.norm(coords[:, None, :] - protein[None, :, :], axis=-1).min()
        note = "   <- discarded, no contact" if contact > 5.0 else ""
        print(f"    chain {chain.id}: {len(atoms):3} atoms, "
              f"{contact:5.2f} A from the protein{note}")
        if contact <= 5.0 and len(atoms) > best_size:
            best, best_size = chain.id, len(atoms)

    if best is None:
        raise RuntimeError("No ligand chain is in contact with the protein")
    print(f"    ligand chosen: chain {best} ({best_size} heavy atoms)")
    return best


def prepare(pdb_id: str, protein_chain: str) -> tuple[pathlib.Path, pathlib.Path, pathlib.Path]:
    """Split protein and ligand out of the crystal and convert to PDBQT."""
    WORK.mkdir(parents=True, exist_ok=True)
    parser = MMCIFParser(QUIET=True)
    model = next(iter(parser.get_structure(pdb_id, str(STRUCTDIR / f"{pdb_id}.cif"))))

    io = PDBIO()
    io.set_structure(model)
    receptor_pdb = WORK / f"{pdb_id}_protein.pdb"
    io.save(str(receptor_pdb), ProteinOnly(protein_chain))

    ligand_chain = pick_ligand_chain(model, protein_chain)
    io.set_structure(model)
    ligand_pdb = WORK / f"{pdb_id}_crystal_ligand.pdb"
    io.save(str(ligand_pdb), LigandOnly(ligand_chain))

    # -xr = rigid receptor; -p 7.4 = protonation at physiological pH
    receptor_pdbqt = WORK / f"{pdb_id}_receptor.pdbqt"
    run([OBABEL, receptor_pdb, "-O", receptor_pdbqt, "-xr", "-p", "7.4"])

    ligand_pdbqt = WORK / f"{pdb_id}_crystal_ligand.pdbqt"
    run([OBABEL, ligand_pdb, "-O", ligand_pdbqt, "-p", "7.4"])

    return receptor_pdbqt, ligand_pdbqt, ligand_pdb


def heavy_atom_rmsd(reference_pdb: pathlib.Path,
                    poses_sdf: pathlib.Path) -> list[float]:
    """RMSD of every pose against the crystal, hydrogens removed from both.

    Both files are converted with `obabel -d` first. Without this the poses
    carry the hydrogens Open Babel added during PDBQT preparation, the atom
    counts disagree with the crystal reference, and obrms returns nonsense.
    """
    reference_sdf = poses_sdf.with_name(poses_sdf.stem + "_ref_noH.sdf")
    poses_noh = poses_sdf.with_name(poses_sdf.stem + "_noH.sdf")
    run([OBABEL, reference_pdb, "-O", reference_sdf, "-d"])
    run([OBABEL, poses_sdf, "-O", poses_noh, "-d"])

    result = run([OBRMS, "--firstonly", reference_sdf, poses_noh])
    values = []
    for line in result.stdout.strip().splitlines():
        if "RMSD" not in line.upper():
            continue
        try:
            values.append(float(line.strip().split()[-1]))
        except (ValueError, IndexError):
            continue
    return values


def redocking() -> list[dict]:
    """TEST 1: put each crystal ligand back and measure the error."""
    print("\n" + "=" * 68)
    print("TEST 1 - Redocking the crystallographic ligands")
    print("=" * 68)

    rows = []
    for pdb_id, (label, protein_chain, ligand_note) in REDOCK_SYSTEMS.items():
        print(f"\n  {pdb_id} - {label} - {ligand_note}")
        receptor, ligand_pdbqt, ligand_pdb = prepare(pdb_id, protein_chain)
        output = WORK / f"{pdb_id}_redock_poses.sdf"

        result = run([
            SMINA, "-r", receptor, "-l", ligand_pdbqt,
            "--autobox_ligand", ligand_pdbqt, "--autobox_add", AUTOBOX_PAD,
            "--exhaustiveness", EXHAUSTIVENESS_REDOCK, "--num_modes", 9,
            "--seed", SEED, "-o", output, "--cpu", CPUS,
        ])
        if result.returncode != 0:
            print(f"    smina failed: {result.stderr[-300:]}")
            continue

        rmsds = heavy_atom_rmsd(ligand_pdb, output)
        if not rmsds:
            print("    could not compute RMSD")
            continue

        top, best = rmsds[0], min(rmsds)
        passed = top < RMSD_PASS
        print(f"    poses: {len(rmsds)}   top-pose RMSD: {top:.2f} A   "
              f"best-pose RMSD: {best:.2f} A")
        print(f"    verdict -> {'PASS' if passed else 'FAIL'}")

        rows.append({
            "pdb_id": pdb_id,
            "domain": label,
            "ligand": ligand_note,
            "n_poses": len(rmsds),
            "top_pose_rmsd_A": round(top, 2),
            "best_pose_rmsd_A": round(best, 2),
            "all_rmsd_A": " ".join(f"{v:.2f}" for v in rmsds),
            "passes_2A": "yes" if passed else "no",
        })
    return rows


def decoy_sanity_check(decoys: pd.DataFrame, frame: pd.DataFrame) -> bool:
    """Are these decoys actually presumed inactive? Check, do not assume.

    A decoy has to be a molecule you believe does NOT bind. An earlier version
    of this script drew them from the ligands of Gal-1 and Gal-3, which fails
    that test badly: galectin ligands are famously cross-reactive, and that
    cross-reactivity is the whole problem this project exists to solve. The
    decoys now come from the general ChEMBL library (step 5b) and this check
    measures whether any known binder slipped through.
    """
    gal9_ids = set(frame[frame["target"] == "Gal-9"]["molecule_chembl_id"])
    known_ids = set(frame["molecule_chembl_id"])
    best_affinity = frame.groupby("molecule_chembl_id")["pchembl"].max()

    n = len(decoys)
    measured_on_gal9 = int(decoys["molecule_chembl_id"].isin(gal9_ids).sum())
    measured_on_any = int(decoys["molecule_chembl_id"].isin(known_ids).sum())
    affinities = decoys["molecule_chembl_id"].map(best_affinity)
    potent = int((affinities >= 5.0).sum())
    sugars = int((decoys["class"] == "carbohydrate").sum())

    print("\n  -- decoy sanity check --")
    print(f"     carbohydrates:                       {sugars}/{n}")
    print(f"     with measured affinity for Gal-9:    {measured_on_gal9}/{n}")
    print(f"     with measured affinity on any gal.:  {measured_on_any}/{n}")
    print(f"     potent somewhere (pChEMBL >= 5):     {potent}/{n}")
    if "max_tanimoto_to_active" in decoys.columns:
        print("     max Tanimoto to an active:           "
              f"{decoys['max_tanimoto_to_active'].max():.2f}")

    contaminated = potent > 0.5 * n or measured_on_gal9 > 0
    if contaminated:
        print("     VERDICT: these are NOT decoys. They are known galectin")
        print("     binders, so the enrichment number below measures nothing")
        print("     about virtual screening and must not be reported as if")
        print("     it did. A valid test needs property-matched compounds")
        print("     from a general library that are presumed inactive.")
    else:
        print("     VERDICT: usable as presumed inactives")
        if sugars < 0.2 * n:
            print("     CAVEAT: the actives are all carbohydrates and these")
            print("     decoys are mostly not, so part of any discrimination")
            print("     may be chemotype separation rather than binding.")
    return not contaminated


def load_decoys() -> pd.DataFrame:
    """Presumed inactives from the general library, built by step 5b.

    Property-matched to the actives on weight and clogP, with no recorded
    activity against Gal-1, Gal-3 or Gal-9, and Morgan Tanimoto below 0.4 to
    every active. "No recorded activity" is not "inactive" - most of these
    compounds have never been tested on a galectin - but that is the standard
    assumption behind any enrichment test, and it is declared here.
    """
    path = LIGDIR / "chembl_decoys.csv"
    if not path.exists():
        print(f"  missing {path.name} - run 05b_decoy_library.py first")
        return pd.DataFrame()
    return pd.read_csv(path)


def embed(smiles: str, name: str):
    """Generate one 3D conformer and minimise it."""
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        return None
    molecule = Chem.AddHs(molecule)
    parameters = AllChem.ETKDGv3()
    parameters.randomSeed = SEED
    if AllChem.EmbedMolecule(molecule, parameters) != 0:
        return None
    try:
        AllChem.MMFFOptimizeMolecule(molecule, maxIters=400)
    except Exception:
        pass
    molecule.SetProp("_Name", name)
    return molecule


def enrichment() -> list[dict]:
    """TEST 2: does docking rank known actives above the noise?"""
    print("\n" + "=" * 68)
    print("TEST 2 - Enrichment: Gal-9 actives versus decoys")
    print("=" * 68)

    receptor = WORK / f"{SCREEN_RECEPTOR}_receptor.pdbqt"
    crystal = WORK / f"{SCREEN_RECEPTOR}_crystal_ligand.pdbqt"
    frame = pd.read_csv(LIGDIR / "chembl_galectin_ligands.csv")

    actives = (frame[frame["target"] == "Gal-9"]
               .sort_values("pchembl", ascending=False)
               .drop_duplicates("smiles")
               .head(N_ACTIVES))
    decoys = load_decoys()
    if decoys.empty:
        return []
    print(f"  actives: {len(actives)}   decoys: {len(decoys)}")
    decoys_valid = decoy_sanity_check(decoys, frame)

    molecules, labels = [], []
    for _, row in actives.iterrows():
        molecule = embed(row["smiles"], row["molecule_chembl_id"])
        if molecule:
            molecules.append(molecule)
            labels.append(("active", row["molecule_chembl_id"], row["pchembl"]))
    for _, row in decoys.iterrows():
        molecule = embed(row["smiles"], row["molecule_chembl_id"])
        if molecule:
            molecules.append(molecule)
            labels.append(("decoy", row["molecule_chembl_id"], None))

    library = WORK / "screen_library.sdf"
    writer = Chem.SDWriter(str(library))
    for molecule in molecules:
        writer.write(molecule)
    writer.close()
    print(f"  3D conformers generated: {len(molecules)}")

    output = WORK / "screen_poses.sdf"
    # Docking the library takes tens of minutes. If poses are already on disk
    # and newer than the library, reuse them: the analysis below can then be
    # re-run freely without paying for the search again.
    reusable = (output.exists() and library.exists()
                and output.stat().st_mtime >= library.stat().st_mtime)
    if reusable:
        print(f"  reusing existing poses: {output.name}")
    else:
        print(f"  docking on {CPUS} cores (this takes a while)...", flush=True)
        result = run([
            SMINA, "-r", receptor, "-l", library,
            "--autobox_ligand", crystal, "--autobox_add", AUTOBOX_PAD,
            "--exhaustiveness", EXHAUSTIVENESS_SCREEN, "--num_modes", 1,
            "--seed", SEED, "-o", output, "--cpu", CPUS,
        ])
        if result.returncode != 0:
            print(f"  smina failed: {result.stderr[-300:]}")
            return []

    supplier = Chem.SDMolSupplier(str(output), removeHs=False)
    rows = []
    for molecule in supplier:
        if molecule is None:
            continue
        name = molecule.GetProp("_Name") if molecule.HasProp("_Name") else ""
        try:
            score = float(molecule.GetProp("minimizedAffinity"))
        except KeyError:
            continue
        match = next((l for l in labels if l[1] == name), None)
        rows.append({
            "molecule_chembl_id": name,
            "label": match[0] if match else "?",
            "pchembl": match[2] if match else None,
            "score_kcal_mol": round(score, 2),
            "mw": round(Descriptors.MolWt(molecule), 1),
        })

    if not rows:
        return []

    data = pd.DataFrame(rows).sort_values("score_kcal_mol")
    data["rank"] = range(1, len(data) + 1)

    n_total = len(data)
    n_actives = int((data["label"] == "active").sum())
    for fraction in (0.05, 0.10, 0.20):
        cut = max(1, int(round(n_total * fraction)))
        found = int((data.head(cut)["label"] == "active").sum())
        expected = n_actives * fraction
        ef = found / expected if expected > 0 else float("nan")
        print(f"  EF{int(fraction * 100):<3} = {ef:5.2f}   "
              f"({found} actives in the top {cut} of {n_total})")

    ranks = data.loc[data["label"] == "active", "rank"].to_numpy()
    n_decoys = n_total - n_actives
    auc = float((n_actives * n_decoys + n_actives * (n_actives + 1) / 2
                 - ranks.sum()) / (n_actives * n_decoys)) if n_decoys else float("nan")
    # Confidence interval: with a few dozen molecules the AUC is very loose,
    # so quoting it to three decimals without the interval is misleading.
    standard_error = float(np.sqrt(auc * (1 - auc) / min(n_actives, n_decoys)))
    low, high = auc - 1.96 * standard_error, auc + 1.96 * standard_error
    print(f"  ROC AUC = {auc:.3f}   95% CI approx [{low:.2f}, {high:.2f}]"
          f"   (0.5 = random)")
    if low <= 0.5 <= high:
        print("    -> the interval contains 0.5: no measurable discrimination")

    if not decoys_valid:
        verdict = ("INVALID: decoys are known galectin binders, "
                   "the comparison measures nothing")
    elif auc > 0.7:
        verdict = "docking discriminates"
    elif auc > 0.6:
        verdict = "weak discrimination"
    else:
        verdict = "no better than random"
    print(f"  verdict -> {verdict}")

    data["auc_roc"] = round(auc, 3)
    data["auc_ci_low"] = round(low, 3)
    data["auc_ci_high"] = round(high, 3)
    data["decoys_valid"] = "yes" if decoys_valid else "no"
    data["verdict"] = verdict
    return data.to_dict("records")


def main() -> int:
    for tool in (SMINA, OBABEL, OBRMS):
        if not tool.exists():
            print(f"{tool} is missing. Create the environment with micromamba first.")
            return 1

    TABLEDIR.mkdir(parents=True, exist_ok=True)

    redock_rows = redocking()
    if redock_rows:
        path = TABLEDIR / "redocking.csv"
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(redock_rows[0]))
            writer.writeheader()
            writer.writerows(redock_rows)
        print(f"\n  table -> {path.relative_to(ROOT)}")

    enrichment_rows = enrichment()
    if enrichment_rows:
        path = TABLEDIR / "enrichment.csv"
        pd.DataFrame(enrichment_rows).to_csv(path, index=False)
        print(f"  table -> {path.relative_to(ROOT)}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
