# Pilot: non-carbohydrate ligands of galectin-9

A preliminary computational study on whether non-carbohydrate ligands of
galectin-9 (Gal-9) can realistically be found — the target of doctoral project
**DC2** in the MSCA doctoral network **LLIMIT** (*Lectin LIgands for Modulation
of ImmuniTy*), hosted at the Department of Pharmaceutical Chemistry,
University of Ljubljana.

Everything here is reproducible from scratch with the scripts in `scripts/`.
No number was entered by hand: structures come from the PDB and affinities from
ChEMBL, both over their public APIs.

---

## Why this study

The galectin binding site is a shallow, polar groove, open to solvent and
evolved to recognise β-galactosides. It is a poor site for a drug, which is why
almost every published inhibitor is still a sugar. DC2 proposes to leave that
chemistry behind: non-carbohydrate ligands, found by virtual screening and
DNA-encoded library (DEL) screening.

This pilot puts numbers on the two questions that come first:

1. How much room is there, really? How many non-carbohydrate Gal-9 ligands are
   already known?
2. Where could a non-sugar ligand bind, and can it be made selective over the
   close relatives Gal-1 and Gal-3?

---

## Results

### 1. Non-carbohydrate Gal-9 ligands barely exist

From every ChEMBL activity with a measured affinity (`05_chembl_ligands.py`):

| Target | Ligands with affinity | Carbohydrate | Non-carbohydrate | % non-carbohydrate |
|---|---|---|---|---|
| **Gal-9** | 81 | 81 | **0** | **0.0 %** |
| Gal-1 | 190 | 182 | 8 | 4.2 % |
| Gal-3 | 984 | 935 | 49 | 5.0 % |

Zero. The gap DC2 proposes to fill is literal, not rhetorical.

*Caveats:* ChEMBL does not cover the entire literature, and the
sugar / non-sugar split is an operational definition stated in the script
(pyranose or furanose ring with ≥2 oxygen substituents). The order of
magnitude is robust; the exact number is arguable.

### 2. Everything that touches the sugar is conserved

`02_selectivity_map.py` defines the pocket by contact with the crystallographic
ligand (4.5 Å), aligns and superposes, then compares residue by residue.

Of **14 pocket residues: 9 conserved, 4 divergent, 1 unresolved** — Pro16, where
the alignment leaves a gap in two of the four proteins, so conservation cannot be
claimed either way.

The nine conserved ones are His61, Asn63, Arg65, Val73, Asn75, Trp82, Glu85,
Arg87 and Gly138. Seven of them (His61, Asn63, Arg65, Asn75, Trp82, Glu85,
Arg87) are the canonical galectin carbohydrate-binding motif; the method
recovers it unprompted, which validates the procedure and explains in one
stroke why carbohydrate ligands are not selective.

The four divergent residues are the selectivity handle:

| Position (Gal-9 N) | Gal-9 C | Gal-1 | Gal-3 |
|---|---|---|---|
| **Arg44** | Arg | **Ser** | Arg |
| **Ala46** | **His** | **Val** | Ala |
| **Asn48** | Asn | Asn | **Asp** |
| **Asn137** | **Gly** | **Asp** | **Ser** |

Superposition quality: 0.61 Å (C-CRD), 0.65 Å (Gal-3), 1.20 Å (Gal-1).

![Selectivity map](results/figures/fig1_selectivity_map.png)

### 3. There is a lipophilic sub-pocket next door, and only in the N-CRD

`03_pocket_detection.py` implements LIGSITE from scratch: grid,
protein-solvent-protein events along 7 directions, clustering.

| | N-CRD (2ZHN) | C-CRD (3NV3) |
|---|---|---|
| Canonical site | 114 Å³, hydrophobicity −1.13 | 93 Å³, −1.53 |
| Nearest neighbour | 96 Å³ at 2.3 Å, −0.29 | 114 Å³ at 3.7 Å, −1.43 |
| Nearest lipophilic pocket | **49 Å³ at 7.2 Å, +0.69** | 43 Å³ at 8.2 Å, +0.97 |

The canonical site is small and distinctly polar in both domains, as expected.
The opportunity is the lipophilic sub-pocket 7.2 Å from the sugar in the N-CRD:
a ligand reaching it would gain apolar surface in a site that is otherwise
relentlessly polar.

How much this separates the two domains should not be oversold. The C-CRD also
has a lipophilic pocket of similar size, but 1 Å further out (8.2 Å), which puts
it just outside the 8 Å cut-off used here to call a pocket "adjacent". That
cut-off is a convention, not a measurement. The honest statement is that the
lipophilic surface sits marginally closer to the sugar site in the N-CRD, which
is a lead worth testing, not a demonstrated selectivity handle.

*Caveats:* this is an in-house implementation, not validated fpocket. It is
useful to orient design, not as proof. The parameters were not picked by eye:
`03b_parameter_scan.py` scans probe radius × PSP threshold and keeps only the
combinations that **recover the known site** without the points percolating
across the whole surface (7 of 16 combinations pass).

![Pocket landscape](results/figures/fig2_pocket_landscape.png)

### 4. Where to attach a PROTAC linker

`07_protac_exit_vector.py` computes per-atom solvent-accessible surface area
for the ligand alone and inside the complex, then checks for a clear corridor
ahead of each candidate atom.

A usable attachment point satisfies three conditions at once: the atom touches
the protein (it is part of the binding epitope), it stays solvent-exposed on
binding, and it has ≥6 Å of clearance. Of 85 heavy atoms, **8 satisfy all
three**; 16 are fully buried and attaching there would kill binding.

The best are the **N-acetyl groups of the GlcNAc units** (C7, C8) and the
**O2 of galactose** — precisely where the literature functionalises LacNAc
derivatives. The analysis reaching the known answer on its own is a second
check that the method does what it claims.

### 5. Does the docking actually work here?

`06_docking_validation.py` runs two tests before any hit list is taken
seriously: redocking the crystallographic ligands, and an enrichment test of
ChEMBL actives against property-matched decoys.

See `results/tables/redocking.csv` and `results/tables/enrichment.csv`.

---

## Structures used

| PDB | Resolution | Role |
|---|---|---|
| 2ZHN | 1.30 Å | Gal-9 N-CRD, human (main receptor) |
| 3NV3 | 1.57 Å | Gal-9 C-CRD, human |
| 3WV6 | 1.95 Å | Full-length Gal-9: both CRDs and the linker |
| 3LSE | 2.69 Å | Gal-9 N-CRD with lactose (redocking control) |
| 3NV2 | 2.34 Å | Gal-9 C-CRD with LacNAc (redocking control) |
| 4Q27 | 1.20 Å | Human galectin-1 (anti-target) |
| 6G0V | 1.09 Å | Human galectin-3 CRD (anti-target) |

---

## Reproducing it

Python analysis stack:

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
```

Docking tools, from conda-forge via micromamba:

```bash
micromamba create -y -p .tools/env -c conda-forge smina openbabel
```

Then, in order:

```bash
.venv/bin/python scripts/01_fetch_structures.py
```

```bash
.venv/bin/python scripts/02_selectivity_map.py
```

```bash
.venv/bin/python scripts/03b_parameter_scan.py
```

```bash
.venv/bin/python scripts/03_pocket_detection.py
```

```bash
.venv/bin/python scripts/04_figures.py
```

```bash
.venv/bin/python scripts/05_chembl_ligands.py
```

```bash
.venv/bin/python scripts/06_docking_validation.py
```

```bash
.venv/bin/python scripts/07_protac_exit_vector.py
```

---

## Layout

```
scripts/     numbered pipeline, each step documented in its own header
data/        structure manifest and the ChEMBL ligand table
results/
  tables/    every number this study reports, as CSV
  figures/   the two figures, plus pocket point clouds for PyMOL/Mol*
```

---

## What this is not

It is not a full virtual screen, and it proposes no compounds for synthesis.
It is the groundwork that decides whether the screen is worth running and
where to point it: quantify the gap, locate where selectivity can be won, find
extra surface to bind to, and check whether the tools work on this target
before trusting any hit list.

Limitations are stated in each section and in the header of each script,
not hidden.

---

## Author

Samantha Fernández Martínez — prepared in support of an application to the
LLIMIT DC2 position.
