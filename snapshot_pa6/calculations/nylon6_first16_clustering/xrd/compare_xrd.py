"""Reproduce the same-cell PA6 powder pattern comparison from the first-batch result table."""
import argparse
import csv
from importlib.metadata import version
import itertools
import json
from pathlib import Path

import numpy as np
from pymatgen.analysis.diffraction.xrd import XRDCalculator
from pymatgen.io.cif import CifParser


LAMBDA = 1.5406  # Cu K-alpha1, angstroms
ANGLE = np.linspace(5.0, 90.0, 8501)
WIDTHS = (0.1, 0.2, 0.3)  # Gaussian FWHM in degrees of 2 theta
MAIN_WIDTH = 0.2


def profile(peaks, fwhm):
    sigma = fwhm / (2 * np.sqrt(2 * np.log(2)))
    y = np.zeros_like(ANGLE)
    for pos, intensity in zip(peaks.x, peaks.y, strict=True):
        left, right = ANGLE.searchsorted([pos - 7 * sigma, pos + 7 * sigma])
        y[left:right] += intensity * np.exp(-0.5 * ((ANGLE[left:right] - pos) / sigma) ** 2)
    return y / np.max(y)


def write_csv(path, header, rows):
    with path.open("w", newline="", encoding="utf-8-sig") as out:
        writer = csv.writer(out)
        writer.writerow(header)
        writer.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("results", type=Path, help="Folder with active_batch_candidates.csv")
    ap.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    args = ap.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.results / "active_batch_candidates.csv").open(encoding="utf-8-sig", newline="") as f:
        records = list(csv.DictReader(f))
    ids = [r["candidate"].removeprefix("nylon6_") for r in records]
    assert len(set(ids)) == len(ids) == 16
    spectra = {w: [] for w in WIDTHS}
    all_peaks = []
    calc = XRDCalculator(wavelength=LAMBDA, symprec=0)
    reference_lattice = None
    for key, row in zip(ids, records, strict=True):
        assert row["optimization"] == "converged" and row["verification"] == "accepted"
        cif = args.results / row["final_cif"]
        (structure,) = CifParser(cif, frac_tolerance=0).parse_structures(primitive=False, on_error="raise")
        assert structure.composition.as_dict() == {"H": 88.0, "C": 48.0, "N": 8.0, "O": 8.0}
        if reference_lattice is None:
            reference_lattice = structure.lattice.matrix
        else:
            assert np.allclose(reference_lattice, structure.lattice.matrix, rtol=0, atol=1e-10)
        # Include out-of-window peaks before convolution to retain their tails at the edges.
        pattern = calc.get_pattern(structure, scaled=False, two_theta_range=(4, 91))
        all_peaks.extend((key, float(x), float(y)) for x, y in zip(pattern.x, pattern.y, strict=True))
        for w in WIDTHS:
            spectra[w].append(profile(pattern, w))

    similarities = {}
    for w, rows in spectra.items():
        arr = np.asarray(rows)
        normalized = arr / np.linalg.norm(arr, axis=1, keepdims=True)
        cosines = normalized @ normalized.T
        assert np.allclose(np.diag(cosines), 1) and np.all(cosines >= 0)
        similarities[w] = np.clip(cosines, 0, 1)

    pairs = list(itertools.combinations(range(len(ids)), 2))
    assert len(pairs) == 120
    write_csv(args.output / "xrd_pairs.csv", ["id1", "id2", "cosine"],
              ((ids[i], ids[j], similarities[MAIN_WIDTH][i,j]) for i,j in pairs))
    write_csv(args.output / "width_sensitivity.csv", ["id1", "id2", *[f"cos_{w:.1f}_deg" for w in WIDTHS]],
              ((ids[i], ids[j], *[similarities[w][i,j] for w in WIDTHS]) for i,j in pairs))
    write_csv(args.output / "powder_peaks.csv", ["id", "two_theta_deg", "integrated_intensity_arb"], all_peaks)
    np.savetxt(args.output / "profiles.csv", np.column_stack([ANGLE, *spectra[MAIN_WIDTH]]),
               delimiter=",", fmt="%.10g", header="two_theta_deg," + ",".join(ids), comments="")
    params = dict(wavelength_A=LAMBDA, two_theta_deg=[5, 90], spacing_deg=0.01, fwhm_deg=MAIN_WIDTH,
                  sensitivity_widths_deg=WIDTHS, comparison="uncentered_cosine_full_gaussian_profile",
                  threshold_strictly_greater_than=0.9999,
                  pymatgen=version("pymatgen"), pymatgen_core=version("pymatgen-core"),
                  sigma_cutoff=7, symprec=0, frac_tolerance=0, primitive=False)
    (args.output / "parameters.json").write_text(json.dumps(params, indent=2) + "\n", encoding="utf-8")
    for w in WIDTHS:
        vals = [similarities[w][i,j] for i,j in pairs]
        idx = int(np.argmax(vals))
        i,j = pairs[idx]
        print(f"FWHM={w} deg, min={min(vals):.9f}, max={max(vals):.9f} ({ids[i]}-{ids[j]}), "
              f"passes={sum(v > 0.9999 for v in vals)}/120")


if __name__ == "__main__":
    main()
