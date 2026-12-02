"""All-atom periodic matching in angstroms for the first 16 fixed-cell endpoints.

Run with pymatgen 2026.10.24 (pymatgen-core 2026.10.31).
The wide internal search tolerance is separate from physical cutoffs on RMSD.
RMSD and maximum displacement each select their own best alignment among
the mappings tried by StructureMatcher in both directions. Origin shifts in
the individual alignments are refined by the mean mapped displacement.
"""
import csv
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path

import numpy as np
from pymatgen.analysis.structure_matcher import ElementComparator, StructureMatcher
from pymatgen.io.cif import CifParser
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

OUT = Path(__file__).resolve().parent
RESULTS = OUT.parent / "nylon6_external_108_gfn2" / "results"
SEARCH_STOL = 3.0
CUTOFFS = (0.025, 0.05, 0.075, 0.10, 0.15, 0.20, 0.25, 0.30)

def inputs():
    with (RESULTS / "active_batch_candidates.csv").open(encoding="utf-8-sig", newline="") as stream:
        manifest = list(csv.DictReader(stream))
    assert len(manifest) == 16 and all(row["verification"] == "accepted" for row in manifest)
    checks = json.loads((RESULTS / "verification_summary.json").read_bytes())
    structures = {}
    for row in manifest:
        name = row["candidate"]
        path = RESULTS / row["final_cif"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == checks[name]["final_sha256"]
        structure, = CifParser(path, frac_tolerance=0).parse_structures(primitive=False)
        assert structure.composition.get_el_amt_dict() == {"C": 48, "H": 88, "N": 8, "O": 8}
        assert np.allclose(structure.lattice.parameters, [9.43, 7.62, 17.46, 90, 90, 67], atol=1e-8, rtol=0)
        structures[name[-4:]] = structure
    return structures

def compare(job):
    id1, id2, s1, s2 = job
    matcher = StructureMatcher(ltol=1e-6, angle_tol=1e-5, stol=SEARCH_STOL, primitive_cell=False,
                               scale=False, attempt_supercell=False, allow_subset=False,
                               comparator=ElementComparator())
    free_length = (s1.volume / len(s1)) ** (1 / 3)
    distances, maxima = [], []
    for ref, moving in ((s1, s2), (s2, s1)):
        match = matcher.get_rms_dist(ref, moving)
        if match is None:
            raise ValueError(f"Alignment failed for {id1}/{id2}; inspect matcher search tolerance.")
        distances.append(tuple(float(n * free_length) for n in match))
        a, b = matcher._process_species([ref, moving])
        a, b, fu, sup = matcher._preprocess(a, b)
        # StructureMatcher.fit uses this max-distance score. Keep searching
        # among all mappings even once a permissible first match is found.
        best_max = matcher._match(a, b, fu, sup, use_rms=False, break_on_match=False)
        maxima.append((float(best_max[0] * free_length), float(np.sqrt(np.mean(best_max[1] ** 2)) * free_length)))
    rms, rms_max = min(distances)
    largest, max_rms = min(maxima)
    return dict(id1=id1, id2=id2, rmsd_A=rms, max_displacement_A=largest,
                matched_0p05_A=largest < 0.05, max_at_rms_alignment_A=rms_max,
                rms_at_max_alignment_A=max_rms, forward_rmsd_A=distances[0][0],
                reverse_rmsd_A=distances[1][0])

def save_csv(path, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def main():
    structures = inputs()
    names = list(structures)
    jobs = [(i, j, structures[i], structures[j]) for i, j in combinations(names, 2)]
    with ProcessPoolExecutor(max_workers=6) as pool:
        pairs = list(pool.map(compare, jobs))
    save_csv(OUT / "structure_pairs.csv", pairs)
    matrix = np.zeros((len(names), len(names)))
    for pair in pairs:
        i, j = names.index(pair["id1"]), names.index(pair["id2"])
        matrix[i,j] = matrix[j,i] = pair["max_displacement_A"]
    tree = linkage(squareform(matrix), method="complete")
    summaries = []
    for cutoff in CUTOFFS:
        clusters = fcluster(tree, np.nextafter(cutoff, 0), criterion="distance")
        groups = {}
        for name, cluster in zip(names, clusters, strict=True):
            groups.setdefault(int(cluster), []).append(name)
        summaries.append(dict(max_displacement_cutoff_A=cutoff, number_pairs=sum(p["max_displacement_A"] < cutoff for p in pairs),
                              number_complete_link_groups=len(groups), groups=" | ".join(" ".join(g) for g in groups.values())))
    save_csv(OUT / "geometry_sensitivity.csv", summaries)
    print("Closest 10 geometric pairs:")
    for p in sorted(pairs, key=lambda r:r["rmsd_A"])[:10]:
        print(p["id1"], p["id2"], round(p["rmsd_A"],6), round(p["max_displacement_A"],6))
    for r in summaries: print(r)

if __name__ == "__main__":
    main()
