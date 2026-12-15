#!/usr/bin/env python3
"""
STEP 1 - Download crystal structures.

Goal
----
Collect the receptors for this study: both carbohydrate-recognition domains
(CRDs) of galectin-9 (the target) plus galectins 1 and 3 (the anti-targets,
used for the selectivity map).

Why these structures
--------------------
Chosen by resolution, and restricted to human protein. Galectin-9 is a
tandem-repeat galectin: two distinct CRDs (N and C) joined by a linker, with
different ligand preferences. They are not interchangeable, so the pilot works
with both.

Output
------
data/structures/*.cif        structures in mmCIF format
data/structures/manifest.csv resolution, method and download date
"""

from __future__ import annotations

import csv
import datetime as dt
import json
import pathlib
import sys
import urllib.error
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUTDIR = ROOT / "data" / "structures"

# PDB ID -> (role in the study, why it was chosen)
TARGETS: dict[str, tuple[str, str]] = {
    "2ZHN": ("Gal-9 N-CRD", "Highest-resolution human N-CRD available"),
    "3NV3": ("Gal-9 C-CRD", "Human C-CRD; the other binding domain of Gal-9"),
    "3WV6": ("Gal-9 full length", "Protease-resistant mutant: both CRDs + linker"),
    "3LSE": ("Gal-9 N-CRD + lactose", "Clean disaccharide complex, for redocking validation"),
    "3NV2": ("Gal-9 C-CRD + LacNAc", "Clean disaccharide complex on the other domain"),
    "4Q27": ("Gal-1 (anti-target)", "Human galectin-1, selectivity reference"),
    "6G0V": ("Gal-3 CRD (anti-target)", "Human galectin-3, the best-studied galectin"),
}

CIF_URL = "https://files.rcsb.org/download/{pdb_id}.cif"
GRAPHQL_URL = "https://data.rcsb.org/graphql"

METADATA_QUERY = """
query($ids:[String!]!){
  entries(entry_ids:$ids){
    rcsb_id
    struct{ title }
    rcsb_entry_info{ resolution_combined experimental_method }
    rcsb_accession_info{ initial_release_date }
  }
}
"""


def fetch_metadata(pdb_ids: list[str]) -> dict[str, dict]:
    """Ask the RCSB data API for title, resolution and experimental method."""
    payload = json.dumps({"query": METADATA_QUERY, "variables": {"ids": pdb_ids}})
    request = urllib.request.Request(
        GRAPHQL_URL,
        data=payload.encode(),
        headers={"Content-Type": "application/json"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        entries = json.load(response)["data"]["entries"]

    metadata = {}
    for entry in entries:
        resolution = entry["rcsb_entry_info"]["resolution_combined"]
        metadata[entry["rcsb_id"]] = {
            "title": entry["struct"]["title"],
            "resolution_A": resolution[0] if resolution else None,
            "method": entry["rcsb_entry_info"]["experimental_method"],
            "released": entry["rcsb_accession_info"]["initial_release_date"][:10],
        }
    return metadata


def download_cif(pdb_id: str, destination: pathlib.Path) -> bool:
    """Download the mmCIF file unless it is already on disk."""
    if destination.exists() and destination.stat().st_size > 0:
        print(f"  {pdb_id}  already downloaded")
        return True
    try:
        with urllib.request.urlopen(CIF_URL.format(pdb_id=pdb_id), timeout=120) as response:
            destination.write_bytes(response.read())
    except urllib.error.URLError as error:
        print(f"  {pdb_id}  ERROR: {error}", file=sys.stderr)
        return False
    size_kb = destination.stat().st_size / 1024
    print(f"  {pdb_id}  downloaded ({size_kb:.0f} kB)")
    return True


def main() -> int:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    pdb_ids = list(TARGETS)

    print(f"Downloading {len(pdb_ids)} structures into {OUTDIR.relative_to(ROOT)}/\n")
    metadata = fetch_metadata(pdb_ids)

    rows = []
    for pdb_id, (role, rationale) in TARGETS.items():
        ok = download_cif(pdb_id, OUTDIR / f"{pdb_id}.cif")
        info = metadata.get(pdb_id, {})
        rows.append(
            {
                "pdb_id": pdb_id,
                "role": role,
                "resolution_A": info.get("resolution_A"),
                "method": info.get("method"),
                "released": info.get("released"),
                "title": info.get("title"),
                "rationale": rationale,
                "downloaded": "yes" if ok else "FAILED",
                "fetched_on": dt.date.today().isoformat(),
            }
        )

    manifest = OUTDIR / "manifest.csv"
    with manifest.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nManifest written to {manifest.relative_to(ROOT)}")
    print(f"{'PDB':6}{'Res(A)':>8}  {'Role':26}{'Title'}")
    for row in rows:
        resolution = row["resolution_A"]
        resolution = f"{resolution:.2f}" if resolution else "n/a"
        print(f"{row['pdb_id']:6}{resolution:>8}  {row['role']:26}{(row['title'] or '')[:50]}")

    return 0 if all(r["downloaded"] == "yes" for r in rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
