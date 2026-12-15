#!/usr/bin/env python3
"""
STEP 3b - Parameter validation for pocket detection.

Why this script exists
----------------------
Any pocket detector has parameters that can be twisted until it shows what you
want to see. For the result to mean anything the parameters have to be fixed
by an independent criterion, that criterion has to be stated, and the scan has
to be shown.

The criterion here is RECOVERING THE KNOWN SITE: the good combination is the
one that produces a cluster overlapping the crystallised sugar (distance < 1 A)
without the points percolating into a single giant pocket wrapping the protein.

Output
------
results/tables/pocket_parameter_scan.csv
"""

from __future__ import annotations

import csv
import importlib.util
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUTDIR = ROOT / "results" / "tables"

PROBES = (0.0, 0.7, 1.0, 1.4)
THRESHOLDS = (3, 4, 5, 6)
MIN_POINTS = 25
REFERENCE = "2ZHN"

# A galectin CRD occupies roughly 17000 A3. A "pocket" above 1000 A3 is not a
# pocket: it is the whole surface, percolated.
PERCOLATION_LIMIT_A3 = 1000.0


def load_module():
    spec = importlib.util.spec_from_file_location(
        "pocket_detection", ROOT / "scripts" / "03_pocket_detection.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main() -> int:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    pocket = load_module()

    atoms, ligand = pocket.load(REFERENCE, "A")
    coords = np.array([atom[0] for atom in atoms])
    elements = [atom[1] for atom in atoms]
    origin = coords.min(axis=0) - 6.0
    shape = tuple(
        int(np.ceil(e / pocket.GRID_SPACING)) + 1
        for e in (coords.max(axis=0) + 6.0 - origin)
    )

    rows = []
    print(f"Scan over {REFERENCE}; criterion: recover the sugar site\n")
    print(f"{'probe':>6} {'PSP':>4} {'clusters':>9} {'largest(A3)':>12} "
          f"{'d_sugar':>9} {'percol.':>8}  verdict")
    print("-" * 78)

    for probe in PROBES:
        pocket.PROBE_RADIUS = probe
        occupancy = pocket.build_occupancy(coords, elements, origin, shape)
        psp = pocket.count_psp(occupancy)

        for threshold in THRESHOLDS:
            labels, n_clusters = pocket.cluster(psp >= threshold)
            clusters = []
            for index in range(1, n_clusters + 1):
                nodes = np.argwhere(labels == index)
                if len(nodes) < MIN_POINTS:
                    continue
                points = nodes * pocket.GRID_SPACING + origin
                distance = float(
                    np.linalg.norm(points[:, None, :] - ligand[None, :, :], axis=-1).min()
                )
                clusters.append((len(nodes) * pocket.GRID_SPACING ** 3, distance))
            clusters.sort(reverse=True)

            largest = clusters[0][0] if clusters else 0.0
            best_distance = min((d for _, d in clusters), default=float("nan"))
            percolates = largest > PERCOLATION_LIMIT_A3
            recovers = best_distance < 1.0

            if percolates:
                verdict = "percolates: whole surface connected"
            elif not clusters:
                verdict = "detects nothing"
            elif recovers:
                verdict = "OK: recovers the sugar site"
            else:
                verdict = f"misses the site (closest {best_distance:.1f} A)"

            rows.append({
                "probe_radius_A": probe,
                "psp_threshold": threshold,
                "n_clusters": len(clusters),
                "largest_volume_A3": round(largest, 1),
                "min_dist_to_sugar_A": round(best_distance, 2) if clusters else "",
                "percolates": "yes" if percolates else "no",
                "recovers_known_site": "yes" if (recovers and not percolates) else "no",
                "verdict": verdict,
            })
            print(f"{probe:>6.1f} {threshold:>4} {len(clusters):>9} {largest:>12.1f} "
                  f"{best_distance if clusters else float('nan'):>9.2f} "
                  f"{'YES' if percolates else 'no':>8}  {verdict}")

    path = OUTDIR / "pocket_parameter_scan.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    good = [r for r in rows if r["recovers_known_site"] == "yes"]
    print(f"\n{len(good)} valid combinations out of {len(rows)}")
    if good:
        best = max(good, key=lambda r: r["n_clusters"])
        print(f"Chosen: probe {best['probe_radius_A']} A, PSP >= {best['psp_threshold']} "
              f"({best['n_clusters']} pockets)")
    print(f"Table -> {path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
