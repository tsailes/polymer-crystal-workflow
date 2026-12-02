"""PE-style periodic coordinate matching for a fixed, possibly oblique cell.

This generalizes ``pe_pnam_candidates_20261020/audits/approx_match_check.py``:
every carbon-anchor seed and lattice isometry is followed by alternating
element-preserving least-squares assignment and global-translation refinement.
The nonorthogonal minimum image is evaluated by pymatgen, and only integer
isometries of the actual lattice metric are allowed.  No material-specific
space-group constraint is imposed here.

This is a multistart local search, not a proof of global optimality.  In
particular, failure to find a feasible mapping is not such a proof.  RMS and
maximum-displacement bounds must be satisfied by *the same* mapping.
"""

from __future__ import annotations

from functools import lru_cache
from typing import Any

import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.util.coord import pbc_shortest_vectors
from scipy.optimize import linear_sum_assignment


@lru_cache(maxsize=16)
def _cached_lattice_isometries(matrix: tuple[float, ...]) -> tuple[tuple[int, ...], ...]:
    cell = np.asarray(matrix, dtype=float).reshape(3, 3)
    lattice = Lattice(cell)
    metric = cell @ cell.T
    operations: set[tuple[int, ...]] = set()
    # Tight lookup tolerances are followed by the explicit metric check below;
    # the default angular tolerance (1 degree) would be unsuitable here.
    for _, _, scale in lattice.find_all_mappings(
        lattice, ltol=1e-8, atol=1e-7, skip_rotation_matrix=True
    ):
        operation = np.rint(scale).astype(int)
        if not np.allclose(scale, operation, rtol=0, atol=1e-10):
            continue
        if abs(round(float(np.linalg.det(operation)))) != 1:
            continue
        if not np.allclose(operation @ metric @ operation.T, metric, rtol=1e-10, atol=1e-9):
            continue
        operations.add(tuple(int(value) for value in operation.ravel()))
    identity = tuple(int(value) for value in np.eye(3, dtype=int).ravel())
    if identity not in operations:
        raise RuntimeError("Lattice-isometry search did not recover the identity")
    return tuple(sorted(operations))


def lattice_isometries(lattice: Lattice) -> list[np.ndarray]:
    """Return sorted integer row-coordinate operations ``f_new = f @ M``.

    Each returned matrix is unimodular and obeys ``M G M.T = G``, with
    ``G = cell @ cell.T``.  These are symmetries of the lattice, not a claim
    that the atoms possess a particular space group.
    """
    key = tuple(float(value) for value in lattice.matrix.ravel())
    return [np.asarray(values, dtype=int).reshape(3, 3) for values in _cached_lattice_isometries(key)]


def assignment(
    first_fractional: np.ndarray,
    second_fractional: np.ndarray,
    lattice: Lattice,
    first_numbers: np.ndarray,
    second_numbers: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Return the element-preserving squared-distance map and Cartesian errors.

    Errors have the same sign as the PE implementation: transformed first
    minus the mapped periodic image of second.  Element blocks are independent
    Hungarian problems and exactly minimize the same total squared distance.
    """
    mapping = np.empty(len(first_fractional), dtype=int)
    residual = np.empty((len(first_fractional), 3), dtype=float)
    for number in np.unique(first_numbers):
        first_indices = np.flatnonzero(first_numbers == number)
        second_indices = np.flatnonzero(second_numbers == number)
        if len(first_indices) != len(second_indices):
            raise ValueError("Element counts differ")
        vectors, squared = pbc_shortest_vectors(
            lattice,
            first_fractional[first_indices],
            second_fractional[second_indices],
            return_d2=True,
        )
        rows, columns = linear_sum_assignment(squared)
        mapping[first_indices[rows]] = second_indices[columns]
        # pymatgen vectors point first -> second; PE errors point second -> first.
        residual[first_indices[rows]] = -vectors[rows, columns]
    return mapping, residual


def _bounds(residual: np.ndarray) -> tuple[float, float]:
    squared = np.einsum("ij,ij->i", residual, residual)
    return float(np.sqrt(np.mean(squared))), float(np.sqrt(np.max(squared)))


def _record(
    mapping: np.ndarray,
    residual: np.ndarray,
    transformed: np.ndarray,
    second_fractional: np.ndarray,
    inverse_cell: np.ndarray,
    operation: np.ndarray,
    shift: np.ndarray,
    steps: int,
    anchor: int,
    target: int,
) -> dict[str, Any]:
    rms, maximum = _bounds(residual)
    wrapped_shift = shift % 1.0
    residual_fractional = residual @ inverse_cell
    images = np.rint(
        transformed + wrapped_shift - second_fractional[mapping] - residual_fractional
    ).astype(int)
    result: dict[str, Any] = {
        "rms_A": rms,
        "max_A": maximum,
        "fractional_isometry_matrix": operation.tolist(),
        "origin_shift_fractional": wrapped_shift.tolist(),
        "atom_mapping": mapping.tolist(),
        "periodic_image_shifts": images.tolist(),
        "mean_residual_cartesian_A": residual.mean(axis=0).tolist(),
        "origin_refinement_steps": steps,
        "anchor_source_index": anchor,
        "anchor_target_index": target,
    }
    # Preserve the historical field for diagonal operations, while making no
    # assumption that every lattice isometry is a sign inversion.
    if np.array_equal(operation, np.diag(np.diag(operation))):
        result["signs"] = np.diag(operation).tolist()
    return result


def select_feasible_mapping(
    records: list[dict[str, Any]], rms_tol: float, max_tol: float
) -> dict[str, Any] | None:
    """Select a witness satisfying both bounds; never combine different maps."""
    feasible = [record for record in records if record["rms_A"] <= rms_tol and record["max_A"] <= max_tol]
    return min(feasible, key=lambda record: (record["rms_A"], record["max_A"])) if feasible else None


def compare(
    first: Structure,
    second: Structure,
    rms_tol: float = 0.02,
    max_tol: float = 0.05,
    *,
    max_steps: int = 100,
) -> dict[str, Any]:
    """Compare two fixed-cell structures with the historical PE search logic.

    Carbon anchoring deliberately matches the PE algorithm.  For compositions
    without carbon, the first site's element is used instead.  All starts are
    refined so diagnostics and feasible-witness selection do not depend on an
    early-exit decision.
    """
    if not first.is_ordered or not second.is_ordered:
        raise ValueError("Only ordered, fully occupied structures are supported")
    if not len(first) or len(first) != len(second):
        raise ValueError("Nonempty structures with equal atom counts required")
    if not all(first.lattice.pbc) or not all(second.lattice.pbc):
        raise ValueError("Three-dimensional PBC required")
    cell = first.lattice.matrix
    if not np.isfinite(cell).all() or abs(np.linalg.det(cell)) < 1e-12:
        raise ValueError("A finite nonsingular lattice is required")
    if not np.allclose(cell, second.lattice.matrix, rtol=0, atol=1e-10):
        raise ValueError("Fixed-cell comparison requires equal lattice matrices")
    if not all(np.isfinite(value) and value >= 0 for value in (rms_tol, max_tol)):
        raise ValueError("Displacement tolerances must be finite and nonnegative")
    if max_steps < 1:
        raise ValueError("max_steps must be positive")
    first_numbers = np.array([site.specie.Z for site in first], dtype=int)
    second_numbers = np.array([site.specie.Z for site in second], dtype=int)
    if not np.array_equal(np.sort(first_numbers), np.sort(second_numbers)):
        raise ValueError("Element counts differ")
    first_fractional = np.asarray(first.frac_coords, dtype=float)
    second_fractional = np.asarray(second.frac_coords, dtype=float)
    if not np.isfinite(first_fractional).all() or not np.isfinite(second_fractional).all():
        raise ValueError("Finite fractional coordinates required")
    inverse_cell = np.linalg.inv(cell)
    operations = lattice_isometries(first.lattice)
    anchor = int(np.flatnonzero(first_numbers == 6)[0]) if 6 in first_numbers else 0
    targets = np.flatnonzero(second_numbers == first_numbers[anchor])
    anchor_best = None
    optimized_records: list[dict[str, Any]] = []
    for operation in operations:
        transformed = first_fractional @ operation
        for target in targets:
            shift = second_fractional[target] - transformed[anchor]
            mapping, residual = assignment(
                transformed + shift, second_fractional, first.lattice, first_numbers, second_numbers
            )
            bounds = _bounds(residual)
            if anchor_best is None or bounds < (anchor_best["rms_A"], anchor_best["max_A"]):
                anchor_best = _record(mapping, residual, transformed, second_fractional, inverse_cell,
                                      operation, shift, 0, anchor, int(target))
            previous_objective = float(np.sum(residual ** 2))
            for step in range(1, max_steps + 1):
                correction = residual.mean(axis=0)
                shift -= correction @ inverse_cell
                next_mapping, next_residual = assignment(
                    transformed + shift, second_fractional, first.lattice, first_numbers, second_numbers
                )
                objective = float(np.sum(next_residual ** 2))
                if objective > previous_objective + max(1e-10, 1e-12 * previous_objective):
                    raise RuntimeError("Translation/assignment refinement increased its objective")
                converged = np.array_equal(mapping, next_mapping) and np.linalg.norm(correction) < 1e-12
                mapping, residual = next_mapping, next_residual
                previous_objective = objective
                if converged:
                    break
            else:
                raise RuntimeError("Origin/assignment refinement did not converge")
            optimized_records.append(_record(
                mapping, residual, transformed, second_fractional, inverse_cell,
                operation, shift, step, anchor, int(target)
            ))
    best = min(optimized_records, key=lambda record: (record["rms_A"], record["max_A"]))
    feasible = select_feasible_mapping(optimized_records, rms_tol, max_tol)
    return {
        "thresholds_A": {"rms": float(rms_tol), "maximum": float(max_tol)},
        "anchor_only_squared_assignment_best": anchor_best,
        "origin_optimized_best": best,
        "origin_optimized_match": feasible,
        "origin_optimized_passes": feasible is not None,
        "number_of_anchor_isometry_starts": len(optimized_records),
        "cell_lattice_isometries": [operation.tolist() for operation in operations],
        "anchor_element_atomic_number": int(first_numbers[anchor]),
        "max_origin_refinement_steps": max(record["origin_refinement_steps"] for record in optimized_records),
        "matching_limitation": "Multistart local translation/assignment refinement; not a global matching proof",
    }
