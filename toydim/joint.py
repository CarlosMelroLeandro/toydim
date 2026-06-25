"""
Joint (kinematic constraint) types.

Every joint provides:
    update(bodies)     — recalculate constr, Di, Dj, f from current body states
    numlin             — number of scalar constraint equations
    body_1, body_2     — body names (body_2 is None for Fix/FixSlide)
    Di, Dj             — Jacobian blocks (numlin × 6)
    constr             — constraint violation vector Φ  (numlin,)
    f                  — right-hand side γ of the acceleration equation (numlin,)

Jacobian convention:  D * q_d  where  q_d[body.index : body.index+6] = [r_d, wP]

Implemented types (matching MATLAB type strings):
    'Fix'      → FixJoint
    'FixSlide' → FixSlideJoint
    'She'      → SphericalJoint
    'Rev'      → RevoluteJoint
    'Rev2'     → RevoluteJoint2
    'Prism'    → PrismaticJoint
    'NormalV0' → NormalV0Joint
"""

from __future__ import annotations
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Callable, Optional
import numpy as np

from .math_utils import skew


class Joint(ABC):
    name: str
    body_1: str
    body_2: Optional[str]
    numlin: int
    constr: np.ndarray
    Di: np.ndarray
    Dj: Optional[np.ndarray]
    f: np.ndarray

    @abstractmethod
    def update(self, bodies: dict) -> None: ...


# ---------------------------------------------------------------------------
# Fix  (6 constraints — body fixed in space)
# ---------------------------------------------------------------------------

@dataclass
class FixJoint(Joint):
    name:   str
    body_1: str
    body_2: Optional[str] = field(default=None, init=False)
    numlin: int            = field(default=6,    init=False)
    constr: np.ndarray     = field(default_factory=lambda: np.zeros(6))
    Di:     np.ndarray     = field(default_factory=lambda: np.eye(6))
    Dj:     None           = field(default=None, init=False)
    f:      np.ndarray     = field(default_factory=lambda: np.zeros(6))

    def update(self, bodies: dict) -> None:
        self.constr = np.zeros(6)
        self.Di     = np.eye(6)
        self.f      = np.zeros(6)


# ---------------------------------------------------------------------------
# FixSlide  (5 constraints — body fixed except translation along local-z)
# ---------------------------------------------------------------------------

@dataclass
class FixSlideJoint(Joint):
    name:   str
    body_1: str
    body_2: Optional[str] = field(default=None, init=False)
    numlin: int            = field(default=5, init=False)
    constr: np.ndarray     = field(default_factory=lambda: np.zeros(5))
    Di:     np.ndarray     = field(default_factory=lambda: np.array([
        [1,0,0,0,0,0],
        [0,0,1,0,0,0],
        [0,0,0,1,0,0],
        [0,0,0,0,1,0],
        [0,0,0,0,0,1],
    ], dtype=float))
    Dj:     None           = field(default=None, init=False)
    f:      np.ndarray     = field(default_factory=lambda: np.zeros(5))

    def update(self, bodies: dict) -> None:
        self.constr = np.zeros(5)
        self.f      = np.zeros(5)


# ---------------------------------------------------------------------------
# Spherical  (3 constraints — point coincidence)
# ---------------------------------------------------------------------------

@dataclass
class SphericalJoint(Joint):
    name:   str
    body_1: str
    body_2: str
    point:  str            # shared point name (must exist in both bodies)
    numlin: int            = field(default=3, init=False)
    constr: np.ndarray     = field(default_factory=lambda: np.zeros(3))
    Di:     np.ndarray     = field(default_factory=lambda: np.zeros((3, 6)))
    Dj:     np.ndarray     = field(default_factory=lambda: np.zeros((3, 6)))
    f:      np.ndarray     = field(default_factory=lambda: np.zeros(3))

    def update(self, bodies: dict) -> None:
        bi = bodies[self.body_1]
        bj = bodies[self.body_2]
        P  = self.point

        self.constr = bj.points[P].rP - bi.points[P].rP

        Qri =  -np.eye(3)
        Qpi =  skew(bi.points[P].sP) @ bi.A
        Qrj =   np.eye(3)
        Qpj = -skew(bj.points[P].sP) @ bj.A

        self.Di = np.hstack([Qri, Qpi])
        self.Dj = np.hstack([Qrj, Qpj])

        self.f  = (skew(bi.w) @ bi.points[P].sP_d
                   - skew(bj.w) @ bj.points[P].sP_d)


# ---------------------------------------------------------------------------
# Revolute  (6 constraints — point coincidence + axis alignment via cross)
# ---------------------------------------------------------------------------

@dataclass
class RevoluteJoint(Joint):
    """Standard revolute joint (Rev).

    Shares point P1 and aligns vector V1 in both bodies.
    Constraint = 5 DoF removed: 3 point + 2 from cross(v_i, v_j)=0,
    but the MATLAB formulation yields 6 rows (cross product gives 3 rows,
    though only 2 are independent — the system relies on regularisation).
    """
    name:   str
    body_1: str
    body_2: str
    point:  str   # joint point name
    vector: str   # joint axis vector name
    numlin: int   = field(default=6, init=False)
    constr: np.ndarray = field(default_factory=lambda: np.zeros(6))
    Di:     np.ndarray = field(default_factory=lambda: np.zeros((6, 6)))
    Dj:     np.ndarray = field(default_factory=lambda: np.zeros((6, 6)))
    f:      np.ndarray = field(default_factory=lambda: np.zeros(6))

    def update(self, bodies: dict) -> None:
        b1 = bodies[self.body_1]
        b2 = bodies[self.body_2]
        P1 = self.point
        V1 = self.vector

        # --- position constraint ---
        c1 = b2.points[P1].rP - b1.points[P1].rP

        Qri1 = -np.eye(3)
        Qpi1 =  skew(b1.points[P1].sP) @ b1.A
        Qrj1 =  np.eye(3)
        Qpj1 = -skew(b2.points[P1].sP) @ b2.A

        f1 = (skew(b1.w) @ b1.points[P1].sP_d
              - skew(b2.w) @ b2.points[P1].sP_d)

        # --- orientation constraint  skew(s_i) * s_j = 0 ---
        s1 = b1.vectors[V1].s
        s2 = b2.vectors[V1].s
        c2 = skew(s1) @ s2  # (3,) — 3 equations, rank 2

        s1_d = b1.vectors[V1].s_d
        s2_d = b2.vectors[V1].s_d

        Qri2 = np.zeros((3, 3))
        Qpi2 =  skew(s2) @ skew(s1) @ b1.A
        Qrj2 = np.zeros((3, 3))
        Qpj2 = -skew(s1) @ skew(s2) @ b2.A

        f2 = (-2.0 * skew(s1_d) @ s2_d
              + skew(s2) @ skew(b1.w) @ s1_d
              - skew(s1) @ skew(b2.w) @ s2_d)

        self.constr = np.concatenate([c1, c2])
        self.Di     = np.block([[Qri1, Qpi1], [Qri2, Qpi2]])
        self.Dj     = np.block([[Qrj1, Qpj1], [Qrj2, Qpj2]])
        self.f      = np.concatenate([f1, f2])


# ---------------------------------------------------------------------------
# Revolute2  (5 constraints — point coincidence + two dot-product = 0)
# ---------------------------------------------------------------------------

@dataclass
class RevoluteJoint2(Joint):
    """Alternative revolute (Rev2): uses two perpendicular vectors instead of cross."""
    name:    str
    body_1:  str
    body_2:  str
    point:   str
    vector1:  str   # axis in body_1
    vector11: str   # perpendicular vector in body_2
    vector12: str   # another perpendicular vector in body_2
    numlin: int     = field(default=5, init=False)
    constr: np.ndarray = field(default_factory=lambda: np.zeros(5))
    Di:     np.ndarray = field(default_factory=lambda: np.zeros((5, 6)))
    Dj:     np.ndarray = field(default_factory=lambda: np.zeros((5, 6)))
    f:      np.ndarray = field(default_factory=lambda: np.zeros(5))

    def update(self, bodies: dict) -> None:
        b1 = bodies[self.body_1]
        b2 = bodies[self.body_2]
        P1  = self.point
        V1  = self.vector1
        V11 = self.vector11
        V12 = self.vector12

        c1 = b2.points[P1].rP - b1.points[P1].rP
        c2 = b1.vectors[V1].s @ b2.vectors[V11].s
        c3 = b1.vectors[V1].s @ b2.vectors[V12].s

        Qri1 = -np.eye(3)
        Qpi1 =  skew(b1.points[P1].sP) @ b1.A
        Qrj1 =  np.eye(3)
        Qpj1 = -skew(b2.points[P1].sP) @ b2.A

        f1 = (skew(b1.w) @ b1.points[P1].sP_d
              - skew(b2.w) @ b2.points[P1].sP_d)

        def _dot_rows(va, vb, da, db, wA, wB, A1):
            # Jacobian rows for constraint  va.s @ vb.s = 0
            Qri = np.zeros((1, 3))
            Qpi = (vb.s @ skew(va.s) @ A1).reshape(1, 3)  # va in body_1
            Qrj = np.zeros((1, 3))
            Qpj = -(va.s @ skew(vb.s) @ b2.A).reshape(1, 3)
            f_row = float(
                -2.0 * (da @ db)
                + vb.s @ skew(wA) @ da
                - va.s @ skew(wB) @ db
            )
            return Qri, Qpi, Qrj, Qpj, f_row

        Qri2, Qpi2, Qrj2, Qpj2, f2 = _dot_rows(
            b1.vectors[V1], b2.vectors[V11],
            b1.vectors[V1].s_d, b2.vectors[V11].s_d,
            b1.w, b2.w, b1.A)
        Qri3, Qpi3, Qrj3, Qpj3, f3 = _dot_rows(
            b1.vectors[V1], b2.vectors[V12],
            b1.vectors[V1].s_d, b2.vectors[V12].s_d,
            b1.w, b2.w, b1.A)

        self.constr = np.array([*c1, c2, c3])
        self.Di = np.block([
            [Qri1, Qpi1],
            [Qri2, Qpi2],
            [Qri3, Qpi3],
        ])
        self.Dj = np.block([
            [Qrj1, Qpj1],
            [Qrj2, Qpj2],
            [Qrj3, Qpj3],
        ])
        self.f = np.array([*f1, f2, f3])


# ---------------------------------------------------------------------------
# Prismatic  (4 constraints — orientation only, allows one translation)
# ---------------------------------------------------------------------------

@dataclass
class PrismaticJoint(Joint):
    """Prismatic joint (Prism): four orientation constraints, no position."""
    name:   str
    body_1: str
    body_2: str
    s1: str   # local vector name in body_1 (slide axis)
    s2: str   # perpendicular vector in body_2
    s3: str   # another perpendicular vector in body_2
    numlin: int     = field(default=4, init=False)
    constr: np.ndarray = field(default_factory=lambda: np.zeros(4))
    Di:     np.ndarray = field(default_factory=lambda: np.zeros((4, 6)))
    Dj:     np.ndarray = field(default_factory=lambda: np.zeros((4, 6)))
    f:      np.ndarray = field(default_factory=lambda: np.zeros(4))

    def update(self, bodies: dict) -> None:
        b1 = bodies[self.body_1]
        b2 = bodies[self.body_2]
        h1, h2, h3 = self.s1, self.s2, self.s3

        def _dot_constraint(nameA_body, vA_name, nameB_body, vB_name):
            vA = nameA_body.vectors[vA_name]
            vB = nameB_body.vectors[vB_name]
            c = float(vA.s @ vB.s)
            Qri = np.zeros((1, 3))
            Qpi = (vB.s @ skew(vA.s) @ nameA_body.A).reshape(1, 3)
            Qrj = np.zeros((1, 3))
            Qpj = -(vA.s @ skew(vB.s) @ nameB_body.A).reshape(1, 3)
            f_row = float(
                -2.0 * (vA.s_d @ vB.s_d)
                + vA.s_d @ skew(nameA_body.w) @ vB.s
                + vB.s_d @ skew(nameB_body.w) @ vA.s
            )
            return c, Qri, Qpi, Qrj, Qpj, f_row

        c1, Qri1, Qpi1, Qrj1, Qpj1, f1 = _dot_constraint(b1, h1, b2, h2)
        c2, Qri2, Qpi2, Qrj2, Qpj2, f2 = _dot_constraint(b1, h1, b2, h3)
        c3, Qri3, Qpi3, Qrj3, Qpj3, f3 = _dot_constraint(b2, h1, b1, h2)
        c4, Qri4, Qpi4, Qrj4, Qpj4, f4 = _dot_constraint(b2, h1, b1, h3)

        self.constr = np.array([c1, c2, c3, c4])
        self.Di = np.block([[Qri1, Qpi1], [Qri2, Qpi2],
                            [Qri3, Qpi3], [Qri4, Qpi4]])
        self.Dj = np.block([[Qrj1, Qpj1], [Qrj2, Qpj2],
                            [Qrj3, Qpj3], [Qrj4, Qpj4]])
        self.f = np.array([f1, f2, f3, f4])


# ---------------------------------------------------------------------------
# NormalV0  (2 constraints — orientation only + potential gradient force)
# ---------------------------------------------------------------------------

@dataclass
class NormalV0Joint(Joint):
    """Two orientation constraints + potential-gradient body force (NormalV0)."""
    name:    str
    body_1:  str
    body_2:  str
    point:   str
    vector1:  str
    vector11: str
    vector12: str
    potential_grad: Callable[[np.ndarray, np.ndarray], np.ndarray]
    numlin: int     = field(default=2, init=False)
    constr: np.ndarray = field(default_factory=lambda: np.zeros(2))
    Di:     np.ndarray = field(default_factory=lambda: np.zeros((2, 6)))
    Dj:     np.ndarray = field(default_factory=lambda: np.zeros((2, 6)))
    f:      np.ndarray = field(default_factory=lambda: np.zeros(2))
    grad:   np.ndarray = field(default_factory=lambda: np.zeros(3))

    def update(self, bodies: dict) -> None:
        b1 = bodies[self.body_1]
        b2 = bodies[self.body_2]
        P1  = self.point
        V1  = self.vector1
        V11 = self.vector11
        V12 = self.vector12

        self.grad = self.potential_grad(b1.points[P1].rP,
                                        b2.points[P1].rP)

        c2 = float(b1.vectors[V1].s @ b2.vectors[V11].s)
        c3 = float(b1.vectors[V1].s @ b2.vectors[V12].s)
        self.constr = np.array([c2, c3])

        def _rows(vA, vB, bodyA, bodyB):
            Qri = np.zeros((1, 3))
            Qpi = (vB.s @ skew(vA.s) @ bodyA.A).reshape(1, 3)
            Qrj = np.zeros((1, 3))
            Qpj = -(vA.s @ skew(vB.s) @ bodyB.A).reshape(1, 3)
            f_r = float(
                -2.0 * (vA.s_d @ vB.s_d)
                + vB.s @ skew(bodyA.w) @ vA.s_d
                - vA.s @ skew(bodyB.w) @ vB.s_d
            )
            return Qri, Qpi, Qrj, Qpj, f_r

        Qri2, Qpi2, Qrj2, Qpj2, f2 = _rows(
            b1.vectors[V1], b2.vectors[V11], b1, b2)
        Qri3, Qpi3, Qrj3, Qpj3, f3 = _rows(
            b1.vectors[V1], b2.vectors[V12], b1, b2)

        self.Di = np.block([[Qri2, Qpi2], [Qri3, Qpi3]])
        self.Dj = np.block([[Qrj2, Qpj2], [Qrj3, Qpj3]])
        self.f  = np.array([f2, f3])


# ---------------------------------------------------------------------------
# Factory: build joint from MATLAB-style type string + kwargs
# ---------------------------------------------------------------------------

def make_joint(name: str, jtype: str, **kwargs) -> Joint:
    """Construct a joint from its MATLAB type string."""
    _map = {
        'Fix':      FixJoint,
        'FixSlide': FixSlideJoint,
        'She':      SphericalJoint,
        'Rev':      RevoluteJoint,
        'Rev2':     RevoluteJoint2,
        'Prism':    PrismaticJoint,
        'NormalV0': NormalV0Joint,
    }
    cls = _map.get(jtype)
    if cls is None:
        raise ValueError(f"Unknown joint type '{jtype}'. "
                         f"Available: {list(_map)}")
    return cls(name=name, **kwargs)
