"""Hydrogen-bond sheets and carbonyl axial register in fixed-cell PA6 endpoints."""
import csv
import itertools
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CALCULATIONS = HERE.parent.parent
sys.path.insert(0, str(CALCULATIONS.parent / "scripts"))
import validate_ordered as geom

RESULTS = CALCULATIONS / "nylon6_external_108_gfn2" / "results"
SYMMETRY = ["x,y,z", "-x+1/2,-y+1/2,z+1/2", "-x,-y,-z", "x+1/2,y+1/2,-z+1/2"]


def read_cif(path):
    lines = path.read_text(encoding="utf8").splitlines()
    ops = [m[1] for line in lines if (m := re.fullmatch(r"\d+ '([^']+)'", line))]
    assert ops == SYMMETRY
    prm = dict(line.split(None, 1) for line in lines if line.startswith("_cell") and " " in line)
    a, b, c = (float(prm["_cell_length_" + k]) for k in "abc")
    assert tuple(float(prm["_cell_angle_" + k]) for k in ("alpha", "beta")) == (90., 90.)
    gamma = np.deg2rad(float(prm["_cell_angle_gamma"]))
    cell = np.array([[a, 0., 0.], [b*np.cos(gamma), b*np.sin(gamma), 0.], [0., 0., c]])
    rows = [line.split() for line in lines if re.match(r"^[UD][CHNO]\d+ [CHNO] ", line)]
    assert len(rows) == 38
    fractional = np.array([[float(k) for k in row[2:5]] for row in rows])
    xyz = np.vstack([(fractional @ matrix.T + shift) % 1. for matrix, shift in geom.OPS])
    return cell, np.array([r[1] for r in rows]*4), np.array([r[0] for r in rows]*4), xyz


def circle(values, period):
    resultant = np.exp(2j*np.pi*np.array(values)/period).mean()
    assert abs(resultant) > .9
    return np.angle(resultant)*period/(2*np.pi)


def separation(x, y, period):
    return abs((x - y + period / 2) % period - period/2)


def analyze(path, identifier):
    cell, elements, labels, frac = read_cif(path)
    _, graph, errors, _ = geom.infer_graph(elements, frac, cell)
    topology, membership = geom.periodic_components(graph)
    assert not errors and geom.check_chemistry(elements, graph)["passed"] and topology["passed"]
    hb = geom.hydrogen_bonds(elements, frac, cell, graph, membership)
    sheets = geom.hydrogen_bond_sheet_topology(graph, hb)
    chains = []
    for comp in topology["components"]:
        ids = [i for i in comp["indices"] if labels[i][1:] == "C2"]
        assert len(ids) == 2
        poles = []
        for c in ids:
            ((n, shift),) = [(j, v) for j, v in graph[c] if elements[j] == "N"]
            poles.append(np.sign((frac[n]+shift-frac[c])[2]))
        assert poles[0] == poles[1] and poles[0] != 0
        z = frac[ids,2]
        assert np.isclose(separation(z[0], z[1], 1.), .5)
        chains.append((poles[0], circle(frac[ids,1], 1.), circle(z, .5)))
    shift = {"parallel_chains_different_sheets": [], "antiparallel_chains_same_sheet": []}
    for (pol1,y1,z1),(pol2,y2,z2) in itertools.combinations(chains, 2):
        dy = separation(y1, y2, 1.)
        assert dy < .12 or dy > .38
        key = None
        if pol1 == pol2 and dy > .38:
            key = "parallel_chains_different_sheets"
        if pol1 != pol2 and dy < .12:
            key = "antiparallel_chains_same_sheet"
        if key:
            shift[key].append(separation(z1, z2, .5) * cell[2,2])
    for values in shift.values():
        assert len(values) == 2 and np.ptp(values) < 1e-7
    contacts = []
    for b in hb["bonds"]:
        n,h,o = (b[k] for k in ("N","H","O"))
        contacts.append({"id":identifier, "N":labels[n], "N_symop":n//38+1,
                         "H":labels[h], "H_symop":h//38+1,
                         "O":labels[o], "O_symop":o//38+1, "O_image_from_H":str(b["oxygen_image_from_H"]),
                         **{k:b[k] for k in ("N_O_A", "H_O_A", "N_H_O_deg", "normal_to_ac_displacement_A")}})
    assert contacts
    summary = {"id":identifier, "hbond_count":len(contacts), "covered_donors":hb["covered_donor_count"],
               "covered_acceptors":hb["covered_acceptor_count"], "two_periodic_ac_hbond_sheets":sheets["passed"],
               "component_size_and_rank":";".join(f"{c['atom_count']}:{c['winding_rank']}" for c in sheets["components"]),
               **{k+"_axial_register_A":v[0] for k,v in shift.items()}}
    for k in ("N_O_A","H_O_A","N_H_O_deg"):
        summary["min_"+k] = min(i[k] for i in contacts)
        summary["max_"+k] = max(i[k] for i in contacts)
    return summary, contacts


def save(name, rows):
    with (HERE/name).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    summary, contacts = [], []
    with (RESULTS/"active_batch_candidates.csv").open(encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            assert row["verification"] == "accepted"
            s, h = analyze(RESULTS/row["final_cif"], row["candidate"][-4:])
            s["relative_energy_meV_per_repeat"] = float(row["relative_meV_C6H11NO_among_accepted"])
            summary.append(s)
            contacts.extend(h)
    save("packing_summary.csv", summary)
    save("hbond_contacts.csv", contacts)
