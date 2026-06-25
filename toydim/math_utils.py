"""
Pure mathematical primitives — direct translations of the MATLAB helpers
in ToyDIMtools/dynamic: A.m, Global.m, Local.m, skew.m, proj.m, dist.m
"""

import numpy as np


def rotation_matrix(p: np.ndarray) -> np.ndarray:
    """3×3 rotation matrix from Euler parameters [e0, e1, e2, e3]."""
    e0, e1, e2, e3 = p
    M = np.array([
        [e0*e0 + e1*e1 - 0.5,  e1*e2 - e0*e3,        e1*e3 + e0*e2       ],
        [e1*e2 + e0*e3,        e0*e0 + e2*e2 - 0.5,  e2*e3 - e0*e1       ],
        [e1*e3 - e0*e2,        e2*e3 + e0*e1,        e0*e0 + e3*e3 - 0.5 ],
    ])
    return 2.0 * M


def euler_global(p: np.ndarray) -> np.ndarray:
    """Global Euler matrix G (3×4).  G(p) maps wP → p_dot/2."""
    e0, e1, e2, e3 = p
    return np.array([
        [-e1,  e0, -e3,  e2],
        [-e2,  e3,  e0, -e1],
        [-e3, -e2,  e1,  e0],
    ])


def euler_local(p: np.ndarray) -> np.ndarray:
    """Local Euler matrix L (3×4).  p_dot = 0.5 * L(p).T @ wP"""
    e0, e1, e2, e3 = p
    return np.array([
        [-e1,  e0,  e3, -e2],
        [-e2, -e3,  e0,  e1],
        [-e3,  e2, -e1,  e0],
    ])


def skew(v: np.ndarray) -> np.ndarray:
    """3×3 skew-symmetric (cross-product) matrix of vector v."""
    a1, a2, a3 = v
    return np.array([
        [ 0.0, -a3,  a2],
        [ a3,  0.0, -a1],
        [-a2,   a1,  0.0],
    ])


def projector(n: np.ndarray) -> np.ndarray:
    """Orthogonal projector onto the plane normal to n:  P = I − n⊗n."""
    return np.eye(3) - np.outer(n, n)


def plane_dist(plane_r: np.ndarray, plane_n: np.ndarray,
               point: np.ndarray) -> float:
    """Signed distance from *point* to a plane defined by point plane_r
    and (unnormalised) normal plane_n."""
    n = plane_n / np.linalg.norm(plane_n)
    return float(n @ (point - plane_r))
