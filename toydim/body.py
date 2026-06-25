"""
Body data structures.

State vector layout per rigid body (13 components):
    [r(3), p(4), r_d(3), wP(3)]

where:
    r   — global position
    p   — Euler parameters (unit quaternion [e0, e1, e2, e3])
    r_d — global linear velocity
    wP  — angular velocity in the body principal frame

State derivative layout (13 components):
    [r_d(3), p_d(4), r_dd(3), alpha_P(3)]

where p_d = 0.5 * L(p).T @ wP  and  alpha_P = d(wP)/dt.
"""

from __future__ import annotations
from dataclasses import dataclass, field
from typing import Callable, Optional
import numpy as np


@dataclass
class BodyGeometry:
    m: float               # total mass
    JP: np.ndarray         # inertia tensor in principal body frame (3×3)


@dataclass
class Point:
    """A material point attached to a body, defined in the body local frame."""
    sPp: np.ndarray        # local coords (3,) — constant

    # updated each ODE step:
    sP:  np.ndarray = field(default_factory=lambda: np.zeros(3))  # global offset
    rP:  np.ndarray = field(default_factory=lambda: np.zeros(3))  # global position
    sP_d: np.ndarray = field(default_factory=lambda: np.zeros(3)) # global velocity
    rP_d: np.ndarray = field(default_factory=lambda: np.zeros(3)) # global velocity


@dataclass
class BodyVector:
    """A direction vector attached to a body, defined in the body local frame."""
    sP: np.ndarray         # local coords (3,) — constant

    # updated each ODE step:
    s:   np.ndarray = field(default_factory=lambda: np.zeros(3))  # global direction
    s_d: np.ndarray = field(default_factory=lambda: np.zeros(3))  # global rate


@dataclass
class Motor:
    """Force actuator applied at a point on a body (local-frame force).

    MATLAB convention (Slieder_Crank_v01.m):
        b.f += A @ (sPp + force)
    where sPp is the local position of the named point and force is
    the actuator force vector, both in body-local coordinates.
    """
    name:  str
    body:  str           # body name
    point: str           # point name in body.points
    force: np.ndarray    # force vector in body LOCAL frame (3,)


@dataclass
class FlexNode:
    """One finite-element node in a flexible body.

    State (per free node, 12 components in ODE vector):
        [deltaP(3), omegaP(3), deltaP_d(3), omegaP_d(3)]

    where deltaP is the displacement from equilibrium xP in the body
    principal frame, and omegaP is the relative angular displacement.
    """
    name:      str
    m:         float        # nodal mass [kg]
    mu:        float        # nodal rotational inertia scalar [kg·m²]
    xP:        np.ndarray   # equilibrium position in body principal frame (3,)
    neighbors: list         # names of neighbouring nodes (spring topology)

    fixed: bool = False     # True → fixed-frame node, excluded from ODE state

    # Initial flexible state (free nodes only):
    deltaP:   np.ndarray = field(default_factory=lambda: np.zeros(3))
    omegaP:   np.ndarray = field(default_factory=lambda: np.zeros(3))
    deltaP_d: np.ndarray = field(default_factory=lambda: np.zeros(3))
    omegaP_d: np.ndarray = field(default_factory=lambda: np.zeros(3))

    # Set by MultibodySystem._setup():
    y_index: int = -1      # 0-based start row in mass matrix; -1 for fixed

    # Derived each ODE step:
    bP: np.ndarray = field(default_factory=lambda: np.zeros(3))   # xP + deltaP
    rP: np.ndarray = field(default_factory=lambda: np.zeros(3))   # global position

    # Per-step external forces (reset each step):
    f: np.ndarray = field(default_factory=lambda: np.zeros(3))
    n: np.ndarray = field(default_factory=lambda: np.zeros(3))


@dataclass
class RigidBody:
    """One rigid body in the multibody system."""

    name: str
    geo: BodyGeometry

    # Initial / current kinematics:
    r:   np.ndarray        # position (3,)
    p:   np.ndarray        # Euler parameters (4,) — must be unit
    r_d: np.ndarray        # global linear velocity (3,)
    wP:  np.ndarray        # angular velocity in body frame (3,)

    g: np.ndarray = field(default_factory=lambda: np.zeros(3))  # body gravity/ext accel

    points:  dict[str, Point]      = field(default_factory=dict)
    vectors: dict[str, BodyVector] = field(default_factory=dict)

    exists:   bool = True
    flexible: bool = False

    # Flexible-body support:
    nodes:     dict = field(default_factory=dict)   # dict[str, FlexNode]
    stiffness: float = 0.0
    G:         np.ndarray = field(default_factory=lambda: np.zeros((0, 0)))

    # Elastic-network (World.ElasticNet) — body-to-body springs:
    net_neighbors: list = field(default_factory=list)  # list[str] body names
    net_stiffness: list = field(default_factory=list)  # list[float]
    net_lengths:   list = field(default_factory=list)  # list[float] L₀² per spring

    # Contact (optional):
    contact:   bool = False
    shape_fn:  Optional[Callable[[np.ndarray], bool]]       = None  # rP_local -> bool
    normal_fn: Optional[Callable[[np.ndarray], np.ndarray]] = None  # rP_local -> n
    box_local: Optional[np.ndarray] = None  # (2,3) bounding box in local frame
    ord:       int   = 0   # bit position in voxel encoder
    delta_contact: float = 0.0

    # Derived quantities (overwritten each ODE step):
    A:   np.ndarray = field(default_factory=lambda: np.eye(3))
    w:   np.ndarray = field(default_factory=lambda: np.zeros(3))
    A_d: np.ndarray = field(default_factory=lambda: np.zeros((3, 3)))

    # Accumulated forces / torques (reset each step):
    f:  np.ndarray = field(default_factory=lambda: np.zeros(3))
    n:  np.ndarray = field(default_factory=lambda: np.zeros(3))
    Tf: np.ndarray = field(default_factory=lambda: np.zeros(3))  # contact force

    # Solved accelerations (filled after linear solve):
    r_dd:    np.ndarray = field(default_factory=lambda: np.zeros(3))
    w_d:     np.ndarray = field(default_factory=lambda: np.zeros(3))
    p_d:     np.ndarray = field(default_factory=lambda: np.zeros(4))

    # Set by MultibodySystem.setup():
    index: int = 0   # start row/col in the 6n mass matrix (0-based)

    # ---------------------------------------------------------------------------
    # Convenience constructors

    def add_point(self, name: str, sPp: np.ndarray) -> None:
        self.points[name] = Point(sPp=np.asarray(sPp, dtype=float).copy())

    def add_vector(self, name: str, sP: np.ndarray) -> None:
        self.vectors[name] = BodyVector(sP=np.asarray(sP, dtype=float).copy())

    def add_node(self, node: 'FlexNode') -> None:
        self.nodes[node.name] = node

    def setup_contact(self,
                      shape_fn: Callable[[np.ndarray], bool],
                      normal_fn: Callable[[np.ndarray], np.ndarray],
                      box_local: np.ndarray,
                      ord: int) -> None:
        self.contact   = True
        self.shape_fn  = shape_fn
        self.normal_fn = normal_fn
        self.box_local = np.asarray(box_local, dtype=float)
        self.ord       = ord

    # ---------------------------------------------------------------------------
    # Factory helpers for standard geometries

    @staticmethod
    def rod(name: str, m: float, h: float, r: float,
            r0: np.ndarray, p0: np.ndarray,
            r_d0: Optional[np.ndarray] = None,
            wP0:  Optional[np.ndarray] = None) -> "RigidBody":
        """Cylindrical rod: length h, radius r, axis along local-y."""
        JP = np.diag([
            m * (3 * r**2 + h**2) / 12.0,
            m * r**2 / 2.0,
            m * (3 * r**2 + h**2) / 12.0,
        ])
        geo = BodyGeometry(m=m, JP=JP)
        return RigidBody(
            name=name, geo=geo,
            r=np.asarray(r0, dtype=float).copy(),
            p=np.asarray(p0, dtype=float).copy(),
            r_d=np.zeros(3) if r_d0 is None else np.asarray(r_d0, dtype=float).copy(),
            wP=np.zeros(3)  if wP0  is None else np.asarray(wP0,  dtype=float).copy(),
        )
