# SPDX-License-Identifier: GPL-2.0-or-later
"""Energy, image counting, XYZ and CN derivative checks using independent formulas."""

import ctypes as ct

import numpy as np


def nonperiodic(lib):
    call = ct.CDLL(str(lib)).pa6_atm
    p = ct.c_void_p
    call.argtypes = [ct.c_int] * 3 + [ct.c_double] * 3 + [p] * 5
    call.restype = ct.c_int
    rng = np.random.default_rng(2306)
    n = 9
    x = rng.normal(size=(n, 3)) * 4
    cn = rng.uniform(1, 4, n)
    ab = np.array(
        [[i + 1, j + 1, 0.0, 0.0, 0.0, 0.0] for i in range(n) for j in range(i + 1, n)]
    )
    cells = np.array([[0, 0.0, 0.0, 0.0, -30.0, -30.0, -30.0, 30.0, 30.0, 30.0]])
    rr = rng.uniform(3, 6, (n, n))
    rr = (rr + rr.T) / 2

    def params(c):
        v = np.empty((n, n, 4))
        v[:, :, 0] = 12 + 0.3 * (c[:, None] ** 2 + c[None, :] ** 2)
        v[:, :, 1] = 0.6 * c[None, :]
        v[:, :, 2] = 0.6 * c[:, None]
        v[:, :, 3] = rr
        return v

    def energy(pos, c):
        p = params(c)
        e = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                for k in range(j + 1, n):
                    u, v, w = pos[j] - pos[i], pos[k] - pos[j], pos[i] - pos[k]
                    a, b, d = u @ u, v @ v, w @ w
                    prod = a * b * d
                    if (
                        max(b, d) >= 1600
                        or prod > float(np.float32(0.01)) * 1600**3
                        or prod <= 0.001
                    ):
                        continue
                    factor = np.sqrt(p[j, i, 0] * p[k, j, 0] * p[i, k, 0]) / prod**1.5
                    r0 = (rr[i, j] * rr[j, k] * rr[k, i]) ** (1 / 3)
                    denom = 1 + 6 * ((4 / 3) * r0 / prod ** (1 / 6)) ** 16
                    e += (
                        factor
                        * (1 + 3 * ((-u) @ v) * ((-v) @ w) * ((-w) @ u) / prod)
                        / denom
                    )
        return e

    a = params(cn)
    out = np.zeros(2 + 4 * n)
    rc = call(
        n,
        len(ab),
        1,
        1600.0,
        float(np.float32(0.01)) * 1600**3,
        1.0,
        *[v.ctypes.data for v in (ab, cells, x, a, out)]
    )
    assert not rc
    assert abs(out[0] - energy(x, cn)) < 1e-12
    f = out[2:].reshape(n, 4)
    h = 2e-5
    errors = []
    for i in range(n):
        for j in range(4):
            dx = np.zeros_like(x)
            dc = np.zeros_like(cn)
            if j < 3:
                dx[i, j] = h
            else:
                dc[i] = h
            dev = (energy(x + dx, cn + dc) - energy(x - dx, cn - dc)) / (2 * h)
            # CP2K accumulates +dE/dR in force%dispersion, but atm_cn holds -dE/dCN.
            errors.append(abs(dev - f[i, j]) if j < 3 else abs(dev + f[i, j]))
    print(
        "Terms",
        out[1],
        "E",
        out[0],
        "max derivative error",
        max(errors),
        "net gradient",
        np.linalg.norm(f[:, :3].sum(0)),
    )
    assert max(errors) < 5e-10 and np.linalg.norm(f[:, :3].sum(0)) < 1.0e-11


def periodic(lib):
    call = ct.CDLL(str(lib)).pa6_atm
    call.argtypes = [ct.c_int] * 3 + [ct.c_double] * 3 + [ct.c_void_p] * 5
    call.restype = ct.c_int
    rng = np.random.default_rng(376)
    n = 6
    x = rng.normal(size=(n, 3)) * 2.0
    cn = rng.uniform(1.0, 4.0, n)
    cut = 40.0
    limit = float(np.float32(0.01)) * cut**6
    s9 = 1.053
    shifts = np.array(
        [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [-10.0, 0.0, 0.0],
            [3.0, 9.0, 0.0],
            [-3.0, -9.0, 0.0],
            [10.0, 0.0, 12.0],
            [87.0, 0.0, 0.0],
        ]
    )
    cells = np.array(
        [
            [i, *t, *(t + x.min(axis=0) - 0.1), *(t + x.max(axis=0) + 0.1)]
            for i, t in enumerate(shifts)
        ]
    )
    ab = np.array(
        [
            [a + 1, b + 1, im, *t]
            for im, t in enumerate(shifts)
            for a in range(n)
            for b in range(n)
            if (im or a < b) and np.linalg.norm(x[a] - x[b] - t) < cut
        ],
        float,
    )
    # Enumerate all cases, without using the kernel's branch or bounding boxes.
    tested = []
    for aa, bb, col, *t in ab:
        a, b = int(aa) - 1, int(bb) - 1
        for row, u in enumerate(shifts):
            if col != 0 and row in [0, col]:
                continue
            for c in range(n):
                if col == row == 0 and c <= max(a, b):
                    continue
                distinct = len({a, b, c})
                w = 1.0 / (4 - distinct) / (3 if col else 1)
                tested.append((a, b, c, int(col), row, w))
    entries = np.array(tested)
    i, j, k, ib, ic = entries[:, :5].astype(int).T
    weights = entries[:, 5]
    rr = rng.uniform(3, 6, (n, n))
    rr = (rr + rr.T) / 2

    def params(c):
        M = np.empty((n, n, 4))
        M[:, :, 0] = (
            11.0
            + 0.7 * (c[:, None] + c[None, :]) ** 2
            + 0.11 * (c[:, None] ** 3 + c[None, :] ** 3)
        )
        M[:, :, 1] = 1.4 * (c[:, None] + c[None, :]) + 0.33 * c[None, :] ** 2
        M[:, :, 2] = M[:, :, 1].T.copy()
        M[:, :, 3] = rr
        return M

    def reference(pos, c):
        M = params(c)
        a = pos[i]
        b = pos[j] + shifts[ib]
        d = pos[k] + shifts[ic]
        u, v, w = b - a, d - b, a - d
        ab, bc, ca = [np.linalg.norm(z, axis=1) for z in (u, v, w)]
        prod = ab * bc * ca
        use = (bc < cut) & (ca < cut) & (prod**2 <= limit) & (prod**2 > 0.001)
        angles = (
            np.prod(
                [-np.sum(e * f, axis=1) for e, f in ((u, v), (v, w), (w, u))], axis=0
            )
            / prod**2
        )
        disp = (M[j, i, 0] * M[k, j, 0] * M[i, k, 0]) ** 0.5
        damping = 1.0 / (
            1.0
            + 6 * ((4 / 3) * (rr[i, j] * rr[j, k] * rr[k, i] / prod) ** (1 / 3)) ** 16
        )
        return (s9 * weights * (1 + 3 * angles) * disp * damping / prod**3)[
            use
        ].sum(), use.sum()

    M = params(cn)
    out = np.zeros(2 + 4 * n)
    assert (
        call(
            n,
            len(ab),
            len(cells),
            cut**2,
            limit,
            s9,
            *[v.ctypes.data for v in (ab, cells, x, M, out)]
        )
        == 0
    )
    val, used = reference(x, cn)
    assert used == out[1] and abs(out[0] - val) < 1.0e-12
    grad = out[2:].reshape(-1, 4)
    step = 1.0e-5
    err = []
    for atom in range(n):
        for axis in range(4):
            dx = np.zeros_like(x)
            dc = np.zeros_like(cn)
            if axis == 3:
                dc[atom] = step
            else:
                dx[atom, axis] = step
            num = (reference(x + dx, cn + dc)[0] - reference(x - dx, cn - dc)[0]) / (
                2 * step
            )
            err.append(abs(num - (-1 if axis == 3 else 1) * grad[atom, axis]))
    print(
        "Periodic",
        int(used),
        "terms, delta E",
        abs(val - out[0]),
        "max derivative error",
        max(err),
    )
    assert max(err) < 5e-10 and np.linalg.norm(grad[:, :3].sum(0)) < 1.0e-11
