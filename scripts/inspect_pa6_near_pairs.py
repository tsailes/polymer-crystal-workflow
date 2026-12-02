"""Inspect two near-coincident PA6 pairs using archived global mapping witnesses.

Reconstructs all atom displacements, chemical and hydrogen-bond graphs, chain
translation diagnostics, bond lengths and backbone torsions. The figure shows
real coordinates and a separately labeled displacement-amplified illustration.
Does not modify the strict analysis or rerun quantum calculations.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import sys
import numpy as np
from pymatgen.io.cif import CifParser

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'snapshot_pa6/scripts'))
import validate_ordered as geom

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def plot_pair(data, report, destination):
    """True ac projection and an explicitly amplified-displacement illustration."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                         'svg.fonttype': 'none', 'axes.spines.top': False,
                         'axes.spines.right': False})
    cell, species, first, second = (data[k] for k in ('cell', 'species', 'first', 'second'))
    # A and C are orthogonal even though a and b are oblique. Dot products give
    # a Cartesian projection on the ac plane, viewed along its normal b*.
    basis = np.column_stack((cell[0] / np.linalg.norm(cell[0]), cell[2] / np.linalg.norm(cell[2])))
    sheet = set(data['sheet_indices'])
    included = {i for i in sheet if species[i] != 'H'}
    translations = [np.array([i, 0, k]) for i in range(-2, 3) for k in range(-2, 3)]
    blue, orange = '#2565A7', '#DD7625'
    fig, axes = plt.subplots(1, 3, figsize=(14.7, 5.45), gridspec_kw={'width_ratios': [1, 1, 1.05]})
    for ax, magnification, title in zip(axes[:2], (1, 10), ('A  Actual coordinate overlay', 'B  Displacements amplified ×10')):
        ax.set_title(title, loc='left', fontweight='bold', fontsize=11, pad=10)
        moving = second + magnification * (first - second)
        for frac, color, width, style, face in ((second, blue, 2.4, '-', blue),
                                               (moving, orange, 1.25, '--', 'white')):
            for edge in data['edges']:
                i, j = edge['i'], edge['j']
                if i not in included or j not in included:
                    continue
                image = np.array(edge['shift'])
                for translation in translations:
                    xy = (np.array([frac[i] + translation, frac[j] + image + translation]) @ cell) @ basis
                    ax.plot(xy[:, 0], xy[:, 1], color=color, lw=width, ls=style, alpha=.92, zorder=2)
            for i in sorted(included):
                shape = {'C': 'o', 'N': 's', 'O': 'D'}[species[i]]
                size = {'C': 21, 'N': 28, 'O': 27}[species[i]]
                coordinates = np.asarray([(frac[i] + t) @ cell @ basis for t in translations])
                visible = ((coordinates[:, 0] > -.4) & (coordinates[:, 0] < 9.9)
                           & (coordinates[:, 1] > -.4) & (coordinates[:, 1] < 9.1))
                ax.scatter(coordinates[visible, 0], coordinates[visible, 1], marker=shape,
                           s=size, facecolors=face, edgecolors=color, lw=.9, zorder=3)
        # Show the same four donor-acceptor connections in the reference frame.
        for bond in data['hbonds']:
            n, h, o = (bond[key] for key in ('N', 'H', 'O'))
            if n not in sheet or o not in sheet:
                continue
            nh_image = next(shift for j, shift in data['adjacency'][n] if j == h)
            no_image = nh_image + np.asarray(bond['oxygen_image_from_H'])
            for translation in translations:
                xy = (np.array([second[n] + translation, second[o] + no_image + translation]) @ cell) @ basis
                ax.plot(xy[:, 0], xy[:, 1], color='#8A9096', lw=.85, ls=(0, (2, 3)), zorder=1)
        ax.set_xlim(0, 9.43)
        ax.set_ylim(0, 8.73)
        ax.set_aspect('equal')
        ax.set_xlabel('Projection on a (Å)')
        ax.set_ylabel('Projection on c (Å)')
        ax.grid(alpha=.12)
        ax.text(.02, .98, 'View normal to ac (b*)\nPart of one H-bonded sheet',
                transform=ax.transAxes, ha='left', va='top', fontsize=8.3,
                bbox=dict(facecolor='white', edgecolor='none', alpha=.86, pad=3))
        if magnification == 10:
            ax.text(.02, .02, 'Illustration: r4476 = r2316 + 10 Δr\nMagnified coordinates are not a new structure.',
                    transform=ax.transAxes, ha='left', va='bottom', fontsize=8.0,
                    bbox=dict(facecolor='white', edgecolor='none', alpha=.92, pad=3))
    axes[0].legend(handles=[Line2D([0], [0], color=blue, lw=2.4, label='2316'),
                           Line2D([0], [0], color=orange, lw=1.25, ls='--', label='4476')],
                   loc='lower right', fontsize=9, framealpha=.95)
    axes[1].legend(handles=[Line2D([0], [0], color=blue, lw=2.4, label='2316 reference'),
                           Line2D([0], [0], color=orange, lw=1.25, ls='--', label='4476 displacement ×10')],
                   loc='lower right', bbox_to_anchor=(1.0, .12), fontsize=8.2, framealpha=.95)
    ax = axes[2]
    ax.set_title('C  Actual displacement statistics', loc='left', fontsize=11, fontweight='bold', pad=10)
    keys = ['all', 'heavy', 'C', 'H', 'N', 'O']
    labels = ['All atoms (152)', 'Heavy atoms (64)', 'C (48)', 'H (88)', 'N (8)', 'O (8)']
    y = np.arange(len(keys))
    rms = [report['element_displacement'][k]['rms_A'] for k in keys]
    maxima = [report['element_displacement'][k]['max_A'] for k in keys]
    ax.barh(y - .17, rms, .30, color='#326B71', label='RMSD')
    ax.barh(y + .17, maxima, .30, color='#ABC9CB', label='Maximum')
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_ylim(6.05, -.65)
    ax.set_xlim(0, .058)
    ax.set_xlabel('Displacement (Å), no amplification')
    ax.axvline(.02, lw=1.1, color='#A74D4D', ls='--')
    ax.text(.0206, 5.80, 'PE RMS limit 0.02 Å', color='#A74D4D', fontsize=8.4, ha='left')
    for index in (0, 1):
        ax.text(maxima[index] + .001, y[index] + .17, f'{maxima[index]:.4f}', va='center', fontsize=8.4)
        ax.text(rms[index] + .001, y[index] - .17, f'{rms[index]:.4f}', va='center', fontsize=8.4)
    ax.grid(axis='x', alpha=.14)
    ax.set_axisbelow(True)
    ax.legend(loc='lower right', fontsize=9, frameon=False)
    fig.suptitle('PA6 2316 and 4476: very similar packing, with small coordinate differences',
                 x=.055, y=.98, ha='left', fontsize=14, fontweight='bold')
    fig.text(.055, .915, 'One global periodic alignment; no independent chain fitting in these overlays.',
             ha='left', fontsize=10, color='#424952')
    fig.text(.055, .045, 'Hydrogens omitted from overlays for clarity; panel C includes all 152 atoms.  '
             'Circles: C · Squares: N · Diamonds: O · Grey dashes: N···O contacts.', fontsize=9, color='#424952')
    fig.text(.055, .010, 'Same 8-contact periodic H-bond graph · ΔE = 1.93893 meV / C₆H₁₁NO · '
             'RMSD = 0.027887 Å · Maximum = 0.046871 Å', fontsize=9.4, color='#253340')
    fig.subplots_adjust(left=.055, right=.985, top=.83, bottom=.19, wspace=.36)
    destination.mkdir(parents=True, exist_ok=True)
    for suffix in ('png', 'svg'):
        fig.savefig(destination / f'pa6_2316_4476_overlay.{suffix}', dpi=250, facecolor='white')
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT / 'analyses/pa6_relaxed_clustering_20261202')
    parser.add_argument('--overwrite', action='store_true', help="Replace only this script's own output files")
    args = parser.parse_args()
    if not __debug__:
        parser.error('Do not disable the source and geometry assertions with -O')
    output = args.output.resolve()
    forbidden = ('snapshot', 'snapshot_pa6', 'analyses/pa6_pe_clustering_20261202')
    if any(output.is_relative_to(ROOT / p) for p in forbidden):
        parser.error('Write the pair inspection outside the frozen inputs and strict analysis')
    own_files = ['pair_details.json', 'pair_2316_4476_aligned.csv', 'pair_0577_1363_aligned.csv',
                 'figures/pa6_2316_4476_overlay.png', 'figures/pa6_2316_4476_overlay.svg']
    if not args.overwrite and any((output / name).exists() for name in own_files):
        parser.error('An inspection output exists; choose a new directory or explicitly use --overwrite')
    output.mkdir(parents=True, exist_ok=True)
    A = ROOT / 'analyses/pa6_pe_clustering_20261202'
    source_paths = {A / 'input_manifest.json', A / 'endpoints.csv', A / 'matching_witnesses.json', ROOT / 'snapshot_pa6/calculations/nylon6_first_round_clustering/results/packing/packing_summary.csv', ROOT / 'snapshot_pa6/calculations/nylon6_first_round_clustering/results/pair_comparison.csv', ROOT / 'snapshot_pa6/scripts/validate_ordered.py'}
    frozen_hashes = {r['path']: r['sha256'] for r in json.loads((A / 'input_manifest.json').read_text())}
    plot_data = None
    endpoints = {r['id']: r for r in csv.DictReader((A / 'endpoints.csv').open())}
    witnesses = json.loads((A / 'matching_witnesses.json').read_text())
    packing = {r['id']: r for r in csv.DictReader((ROOT / 'snapshot_pa6/calculations/nylon6_first_round_clustering/results/packing/packing_summary.csv').open(encoding='utf-8-sig'))}
    xrd = {tuple(sorted((r['id1'], r['id2']))): r for r in csv.DictReader((ROOT / 'snapshot_pa6/calculations/nylon6_first_round_clustering/results/pair_comparison.csv').open(encoding='utf-8-sig'))}
    reports = []
    for desired in ({'2316', '4476'}, {'0577', '1363'}):
        w = next((w for w in witnesses if {w['first_id'], w['second_id']} == desired))
        for identifier in desired:
            source = ROOT / endpoints[identifier]['final_cif']
            assert digest(source) == endpoints[identifier]['final_sha256'] == frozen_hashes[source.relative_to(ROOT).as_posix()]
            source_paths.add(source)
        s1, = CifParser(ROOT / endpoints[w['first_id']]['final_cif'], frac_tolerance=0).parse_structures(primitive=False, on_error='raise')
        s2, = CifParser(ROOT / endpoints[w['second_id']]['final_cif'], frac_tolerance=0).parse_structures(primitive=False, on_error='raise')
        m = w['origin_optimized_best']
        M = np.array(m['fractional_isometry_matrix'])
        mapping = np.array(m['atom_mapping'])
        images = np.array(m['periodic_image_shifts'])
        shift = np.array(m['origin_shift_fractional'])
        f1 = s1.frac_coords @ M + shift
        f2 = s2.frac_coords[mapping] + images
        cell = s1.lattice.matrix
        species = np.array([str(s) for s in s1.species])
        diff = (f1 - f2) @ cell
        distances = np.linalg.norm(diff, axis=1)
        assert np.isclose(np.sqrt(np.mean(distances ** 2)), m['rms_A'], rtol=0, atol=1e-12)
        assert np.isclose(distances.max(), m['max_A'], rtol=0, atol=1e-12)
        element = {}
        for element_name in ['C', 'H', 'N', 'O', 'heavy', 'all']:
            mask = species != 'H' if element_name == 'heavy' else np.ones(len(species), bool) if element_name == 'all' else species == element_name
            element[element_name] = {'count': int(mask.sum()), 'rms_A': float(np.sqrt(np.mean(distances[mask] ** 2))), 'max_A': float(distances[mask].max()), 'median_A': float(np.median(distances[mask]))}
        e1, g1, err1, _ = geom.infer_graph(species, f1, cell)
        e2, g2, err2, _ = geom.infer_graph(species, f2, cell)
        topology1, mem1 = geom.periodic_components(g1)
        topology2, mem2 = geom.periodic_components(g2)
        sets1 = {geom.canonical_edge(e['i'], e['j'], e['shift']): e['distance_A'] for e in e1}
        sets2 = {geom.canonical_edge(e['i'], e['j'], e['shift']): e['distance_A'] for e in e2}
        h1 = geom.hydrogen_bonds(species, f1, cell, g1, mem1)
        h2 = geom.hydrogen_bonds(species, f2, cell, g2, mem2)
        ht1 = geom.hydrogen_bond_sheet_topology(g1, h1)
        ht2 = geom.hydrogen_bond_sheet_topology(g2, h2)
        hbkey = lambda h: (h['N'], h['H'], h['O'], *h['oxygen_image_from_H'])
        hbs1 = {hbkey(h): h for h in h1['bonds']}
        hbs2 = {hbkey(h): h for h in h2['bonds']}
        assert not err1 and (not err2) and topology1['passed'] and topology2['passed']
        assert set(sets1) == set(sets2)
        assert set(hbs1) == set(hbs2)
        chainreports = []
        for cid, c in enumerate(topology1['components']):
            inds = np.array(c['indices'])
            d = diff[inds]
            translation = d.mean(axis=0)
            centered = d - translation
            potential = {int(inds[0]): np.zeros(3, int)}
            queue = [int(inds[0])]
            for i in queue:
                for j, sh in g1[i]:
                    if j not in potential:
                        potential[j] = potential[i] + sh
                        queue.append(j)
            u = np.array([potential[int(i)] for i in inds])
            xyz1 = (f1[inds] + u) @ cell
            xyz2 = (f2[inds] + u) @ cell
            x = xyz1 - xyz1.mean(axis=0)
            y = xyz2 - xyz2.mean(axis=0)
            U, S, Vt = np.linalg.svd(x.T @ y)
            Q = U @ np.diag([1.0, 1.0, np.linalg.det(U @ Vt)]) @ Vt
            rigid = x @ Q - y
            chainreports.append({'chain_id': cid, 'atom_count': len(inds), 'translation_cartesian_A': translation.tolist(), 'translation_magnitude_A': float(np.linalg.norm(translation)), 'rms_before_chain_alignment_A': float(np.sqrt(np.mean(np.sum(d * d, axis=1)))), 'rms_after_chain_translation_A': float(np.sqrt(np.mean(np.sum(centered * centered, axis=1)))), 'rms_after_chain_rigid_fit_A': float(np.sqrt(np.mean(np.sum(rigid * rigid, axis=1))))})
        metrics = {}
        for k in ('N_O_A', 'H_O_A', 'N_H_O_deg'):
            v1 = np.array([hbs1[i][k] for i in sorted(hbs1)])
            v2 = np.array([hbs2[i][k] for i in sorted(hbs1)])
            metrics[k] = {'first_range': [float(v1.min()), float(v1.max())], 'second_range': [float(v2.min()), float(v2.max())], 'max_abs_change': float(np.max(np.abs(v1 - v2))), 'rms_change': float(np.sqrt(np.mean((v1 - v2) ** 2)))}
        pair = tuple(sorted(desired))
        axial = {k: {'first': float(packing[w['first_id']][k]), 'second': float(packing[w['second_id']][k]), 'abs_change': abs(float(packing[w['first_id']][k]) - float(packing[w['second_id']][k]))} for k in ('parallel_chains_different_sheets_axial_register_A', 'antiparallel_chains_same_sheet_axial_register_A')}
        bc = {}
        for key in sets1:
            kind = ''.join(sorted([species[key[0]], species[key[1]]]))
            bc.setdefault(kind, []).append(abs(sets1[key] - sets2[key]))
        torsion_changes = []

        def torsion(points):
            p0, p1, p2, p3 = points
            b0 = -(p1 - p0)
            b1 = p2 - p1
            b2 = p3 - p2
            b1 = b1 / np.linalg.norm(b1)
            v = b0 - np.dot(b0, b1) * b1
            v /= np.linalg.norm(v)
            z = b2 - np.dot(b2, b1) * b1
            z /= np.linalg.norm(z)
            return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), z), np.dot(v, z))))
        for i in range(len(species)):
            if species[i] not in ('C', 'N'):
                continue
            for j, sij in g1[i]:
                if j <= i or species[j] not in ('C', 'N'):
                    continue
                left = [(l, sh) for l, sh in g1[i] if l != j and species[l] in ('C', 'N')]
                right = [(k, sh) for k, sh in g1[j] if k != i and species[k] in ('C', 'N')]
                assert len(left) == len(right) == 1
                l, sil = left[0]
                k, sjk = right[0]
                angles = []
                for frac in (f1, f2):
                    angles.append(torsion(np.array([frac[l] + sil, frac[i], frac[j] + sij, frac[k] + sij + sjk]) @ cell))
                torsion_changes.append(abs((angles[0] - angles[1] + 180) % 360 - 180))
        report = {'backbone_torsion_count': len(torsion_changes), 'maximum_backbone_torsion_change_deg': max(torsion_changes), 'rms_backbone_torsion_change_deg': float(np.sqrt(np.mean(np.array(torsion_changes) ** 2))), 'chain_centroid_translation_fraction_of_total_squared_displacement': float(np.mean([c['translation_magnitude_A'] ** 2 for c in chainreports]) / element['all']['rms_A'] ** 2), 'pair': pair, 'first_id': w['first_id'], 'second_id': w['second_id'], 'element_displacement': element, 'chain_decomposition': chainreports, 'covalent_graph_exactly_preserved': True, 'covalent_edge_count': len(sets1), 'maximum_bond_length_change_A': max((abs(sets1[k] - sets2[k]) for k in sets1)), 'bond_changes_by_type': {k: {'count': len(v), 'max_A': max(v), 'rms_A': float(np.sqrt(np.mean(np.array(v) ** 2)))} for k, v in bc.items()}, 'hbond_graph_including_images_exactly_preserved': True, 'hbond_count': len(hbs1), 'both_hbond_sheet_topologies_pass': ht1['passed'] and ht2['passed'], 'hbond_geometric_changes': metrics, 'axial_register_from_archive': axial, 'xrd_cosine': float(xrd[pair]['xrd_cosine']), 'energy_gap_meV_per_repeat': float(xrd[pair]['energy_gap_meV_per_repeat'])}
        report['coordinate_csv'] = f'pair_{pair[0]}_{pair[1]}_aligned.csv'
        report['cell_matrix_A'] = cell.tolist()
        report['chain_alignment_note'] = 'Per-chain rigid-fit values are diagnostics on one covalent spanning-tree image, not the periodic equivalence test or the plotted alignment.'
        reports.append(report)
        if pair == ('2316', '4476'):
            plot_data = dict(cell=cell, species=species, first=f1, second=f2, edges=e1, adjacency=g2, hbonds=h2['bonds'], sheet_indices=ht2['components'][0]['indices'], report=report)
        rows = [{'index': i, 'element': str(species[i]), 'chain': mem1[i], **{f'first_frac_{a}': float(f1[i, j]) for j, a in enumerate('xyz')}, **{f'second_frac_{a}': float(f2[i, j]) for j, a in enumerate('xyz')}, 'displacement_A': float(distances[i])} for i in range(len(species))]
        with (output / f'pair_{pair[0]}_{pair[1]}_aligned.csv').open('w', newline='') as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    plot_pair(plot_data, plot_data['report'], output / 'figures')
    provenance = dict(script='scripts/inspect_pa6_near_pairs.py', script_sha256=digest(Path(__file__)), sources=[dict(path=p.relative_to(ROOT).as_posix(), sha256=digest(p)) for p in sorted(source_paths)], libraries={name: version(name) for name in ('numpy', 'pymatgen', 'pymatgen-core', 'matplotlib')}, alignment='Saved best-RMS global periodic mapping from the strict PE-style analysis; no new geometry optimization', hydrogen_bond_criterion=dict(max_N_O_A=3.5, max_H_O_A=2.6, min_N_H_O_deg=120), figure=dict(pair=['2316', '4476'], projection='Orthogonal projection onto the ac plane, viewed normal to ac along b*', crop_x_A=[0, 9.43], crop_z_A=[0, 8.73], atoms_shown='Heavy atoms in part of one periodic hydrogen-bonded sheet; neighboring a/c images preserve boundary-crossing bonds', panel_A_scale=1, panel_B_displacement_amplification=10, panel_C_scope='All 152 atoms using the original unamplified global mapping'), limitations=['Near-identical packing and contact topology support a candidate-family grouping, but do not prove a shared relaxed minimum or energy basin.'])
    (output / 'pair_details.json').write_text(json.dumps(dict(provenance=provenance, pairs=reports), indent=2) + '\n')
    print(json.dumps(dict(output=str(output), pairs=[dict(pair=r['pair'], rms_A=r['element_displacement']['all']['rms_A'], max_A=r['element_displacement']['all']['max_A'], hbond_graph_same=r['hbond_graph_including_images_exactly_preserved']) for r in reports]), indent=2))

if __name__ == "__main__":
    main()
