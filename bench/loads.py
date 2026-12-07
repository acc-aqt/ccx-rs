"""Consistent nodal forces for a traction field on mesh faces (for loads *DLOAD cannot express,
e.g. the parabolic end shear of the Timoshenko cantilever)."""

from collections import defaultdict

import numpy as np

_G, _W = np.polynomial.legendre.leggauss(5)


def _quad_shapes(xi, eta, n):
    if n == 4:
        sx, sy = np.array([-1, 1, 1, -1]), np.array([-1, -1, 1, 1])
        N = 0.25 * (1 + sx * xi) * (1 + sy * eta)
        dxi = 0.25 * sx * (1 + sy * eta)
        deta = 0.25 * sy * (1 + sx * xi)
        return N, dxi, deta
    sx = np.array([-1, 1, 1, -1, 0, 1, 0, -1])
    sy = np.array([-1, -1, 1, 1, -1, 0, 1, 0])
    N, dxi, deta = np.zeros(8), np.zeros(8), np.zeros(8)
    for a in range(4):
        p, q = 1 + sx[a] * xi, 1 + sy[a] * eta
        N[a] = 0.25 * p * q * (sx[a] * xi + sy[a] * eta - 1)
        dxi[a] = 0.25 * sx[a] * q * (2 * sx[a] * xi + sy[a] * eta)
        deta[a] = 0.25 * sy[a] * p * (sx[a] * xi + 2 * sy[a] * eta)
    for a in (4, 6):
        N[a] = 0.5 * (1 - xi * xi) * (1 + sy[a] * eta)
        dxi[a] = -xi * (1 + sy[a] * eta)
        deta[a] = 0.5 * sy[a] * (1 - xi * xi)
    for a in (5, 7):
        N[a] = 0.5 * (1 + sx[a] * xi) * (1 - eta * eta)
        dxi[a] = 0.5 * sx[a] * (1 - eta * eta)
        deta[a] = -eta * (1 + sx[a] * xi)
    return N, dxi, deta


def _tri_shapes(xi, eta, n):
    l1, l2, l3 = 1 - xi - eta, xi, eta
    if n == 3:
        return np.array([l1, l2, l3]), np.array([-1.0, 1, 0]), np.array([-1.0, 0, 1])
    N = np.array(
        [
            l1 * (2 * l1 - 1),
            l2 * (2 * l2 - 1),
            l3 * (2 * l3 - 1),
            4 * l1 * l2,
            4 * l2 * l3,
            4 * l3 * l1,
        ]
    )
    dxi = np.array([1 - 4 * l1, 4 * l2 - 1, 0, 4 * (l1 - l2), 4 * l3, -4 * l3])
    deta = np.array([1 - 4 * l1, 0, 4 * l3 - 1, -4 * l2, 4 * l2, 4 * (l1 - l3)])
    return N, dxi, deta


def _points(n):
    """(xi, eta, weight, shape function) on the face's parent domain."""
    if n in (4, 8):
        for a, wa in zip(_G, _W, strict=True):
            for b, wb in zip(_G, _W, strict=True):
                yield a, b, wa * wb, _quad_shapes
    else:  # collapsed (Duffy) square -> triangle
        for a, wa in zip(_G, _W, strict=True):
            for b, wb in zip(_G, _W, strict=True):
                u, v = (1 + a) / 2, (1 + b) / 2
                yield u * (1 - v), v, wa * wb * (1 - v) / 4, _tri_shapes


def traction_forces(mesh, faces, traction):
    """Nodal forces {node: [fx, fy, fz]} equivalent to traction(x, y, z) -> (tx, ty, tz)."""
    forces = defaultdict(lambda: np.zeros(3))
    for face in faces:
        xyz = np.array([mesh.nodes[n] for n in face.nodes])
        count = len(face.nodes)
        for xi, eta, w, shapes in _points(count):
            N, dxi, deta = shapes(xi, eta, count)
            area = np.linalg.norm(np.cross(dxi @ xyz, deta @ xyz))
            t = np.asarray(traction(*(N @ xyz)))
            for n, value in zip(face.nodes, N, strict=True):
                forces[n] += value * t * area * w
    return dict(forces)


def line_weights(positions, quadratic):
    """Length each node of a straight element-edge line carries under a uniform line load:
    positions are the nodes' coordinates along the line, in order. Linear edges give each end
    half their length; a quadratic edge (corner, midside, corner) 1/6, 4/6, 1/6 of it."""
    step = 2 if quadratic else 1
    shares = (1 / 6, 4 / 6, 1 / 6) if quadratic else (1 / 2, 1 / 2)
    weights = [0.0] * len(positions)
    for first in range(0, len(positions) - 1, step):
        length = positions[first + step] - positions[first]
        for offset, share in enumerate(shares):
            weights[first + offset] += share * length
    return weights
