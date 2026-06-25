"""
Contact detection and response.

Port of ToyDIMtools/contact/Pic.m and contact/contact.m.

Voxel grid scheme:
  - The world bounding box is divided into uniform voxels of size `delta`.
  - Three bit-arrays (encoder_x, encoder_y, encoder_z) record which bodies
    occupy each voxel slice along each axis.  Each body occupies one bit
    (body.ord).
  - For each voxel a body occupies, the six face-adjacent voxels are checked.
    If another earlier body's bit is set in all three axis encoders at the
    neighbour voxel, the pair is a candidate for contact.
  - Penetration depth is found by bisection (contact_bisect).
  - Force model: Hunt-Crossley  F = K * delta^(3/2), directed by the
    surface normal of the opposing body.
"""

from __future__ import annotations
import numpy as np
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .body import RigidBody


# ---------------------------------------------------------------------------
# World contact configuration
# ---------------------------------------------------------------------------

@dataclass
class ContactConfig:
    delta: float                    # voxel edge length
    world_box: np.ndarray           # (2,3): [min_corner, max_corner]
    K: float = 2e4                  # Hunt-Crossley stiffness
    tol: float = 1e-3               # bisection convergence tolerance
    debug: bool = False

    # built during setup():
    min_idx: np.ndarray = field(default_factory=lambda: np.ones(3, int))
    max_idx: np.ndarray = field(default_factory=lambda: np.zeros(3, int))
    encoder_x: np.ndarray = field(default_factory=lambda: np.zeros(1, int))
    encoder_y: np.ndarray = field(default_factory=lambda: np.zeros(1, int))
    encoder_z: np.ndarray = field(default_factory=lambda: np.zeros(1, int))
    contact_occurred: bool = False

    def setup(self) -> None:
        """Compute voxel index ranges and allocate encoder arrays."""
        box = self.world_box
        n = np.ceil((box[1] - box[0]) / self.delta).astype(int) + 2
        self.min_idx = np.ones(3, int)
        self.max_idx = n
        # +1 for 1-based compatible indexing (index 0 unused)
        size = int(np.max(n)) + 1
        self.encoder_x = np.zeros(size * 2, dtype=np.int64)
        self.encoder_y = np.zeros(size * 2, dtype=np.int64)
        self.encoder_z = np.zeros(size * 2, dtype=np.int64)

    def reset_encoders(self) -> None:
        self.encoder_x[:] = 0
        self.encoder_y[:] = 0
        self.encoder_z[:] = 0
        self.contact_occurred = False


# ---------------------------------------------------------------------------
# Bisection contact finder (contact.m)
# ---------------------------------------------------------------------------

def contact_bisect(
    P: np.ndarray, Q: np.ndarray,
    body_a: "RigidBody", body_b: "RigidBody",
    tol: float,
) -> tuple[int, float, np.ndarray, np.ndarray]:
    """Find the contact point between two bodies by bisection.

    Returns:
        (indentation, penetration_depth, P_contact, Q_contact)

    indentation codes:
        0  — surface-to-surface contact found
        1  — body-to-body (mutual) penetration
        2  — both points already inside opposite bodies (grid too coarse)
        3  — P inside body_b
        4  — Q inside body_a
    """
    def inside_a(r): return body_a.shape_fn(body_a.A.T @ (r - body_a.r))
    def inside_b(r): return body_b.shape_fn(body_b.A.T @ (r - body_b.r))

    if inside_b(P) or inside_a(Q):
        code = 2 if (inside_b(P) and inside_a(Q)) else (3 if inside_b(P) else 4)
        return code, 0.0, P, Q

    P_m = (P + Q) / 2.0
    Q_m = P_m.copy()

    # Advance P_m to the surface of body_a
    for _ in range(100):
        if not inside_a(P_m):
            break
        P_m = (P_m + Q) / 2.0

    # Advance Q_m to the surface of body_b
    for _ in range(100):
        if not inside_b(Q_m):
            break
        Q_m = (P + Q_m) / 2.0

    if inside_a(Q_m):
        # Mutual penetration — bisect both
        indentation = 1
        for _ in range(200):
            if np.linalg.norm(P - P_m) <= tol:
                break
            P_new = (P + P_m) / 2.0
            if inside_b(P_new):
                P_m = P_new
            else:
                P = P_new
        for _ in range(200):
            if np.linalg.norm(Q - Q_m) <= tol:
                break
            Q_new = (Q + Q_m) / 2.0
            if inside_a(Q_new):
                Q_m = Q_new
            else:
                Q = Q_new
    else:
        # Surface-to-surface
        indentation = 0
        for _ in range(200):
            if np.linalg.norm(P - P_m) <= tol:
                break
            P_new = (P + P_m) / 2.0
            if inside_a(P_new):
                P = P_new
            else:
                P_m = P_new
        for _ in range(200):
            if np.linalg.norm(Q - Q_m) <= tol:
                break
            Q_new = (Q + Q_m) / 2.0
            if inside_b(Q_new):
                Q = Q_new
            else:
                Q_m = Q_new

    return indentation, float(np.linalg.norm(P - Q)), P, Q


# ---------------------------------------------------------------------------
# Voxel sweep — Pic.m
# ---------------------------------------------------------------------------

def _voxel_ids(body: "RigidBody", cfg: ContactConfig) -> tuple[np.ndarray, np.ndarray]:
    """Compute voxel start/end indices for a body's bounding box."""
    box_local = body.box_local                   # (2,3) in local frame
    box_1_global = body.A @ box_local[0] + body.r
    box_2_global = body.A @ box_local[1] + body.r
    world_max = cfg.world_box[1]
    d = cfg.delta
    id_start = (np.floor((world_max - box_2_global) / d)).astype(int) + cfg.min_idx
    id_end   = (np.floor((world_max - box_1_global) / d)).astype(int) + cfg.min_idx
    return id_start, id_end


def _apply_force(body_a: "RigidBody", rAP: np.ndarray,
                 body_b: "RigidBody", rBP: np.ndarray,
                 depth: float, K: float) -> None:
    f = K * depth ** 1.5
    af =  f * body_b.normal_fn(rBP)
    bf = -f * body_a.normal_fn(rAP)
    if depth > body_a.delta_contact:
        body_a.delta_contact = depth
        body_a.Tf = af
        body_b.Tf = bf


def pic(body: "RigidBody", body_name: str, body_idx: int,
        t: float, bodies: dict, body_list: list[str],
        cfg: ContactConfig) -> None:
    """Voxel sweep for `body`, checking face-adjacent voxels against
    all earlier bodies in body_list.  Updates body.Tf for contact forces."""

    id_ini, id_end = _voxel_ids(body, cfg)
    world_max = cfg.world_box[1]
    d = cfg.delta
    min_i = cfg.min_idx
    max_i = cfg.max_idx

    # Safety check: bounding box within world
    if (np.any(id_ini < min_i) or np.any(id_end > max_i)):
        body.exists = False
        return

    bit = np.int64(1) << body.ord

    def _check_neighbour(x_id, y_id, z_id):
        if (cfg.encoder_x[x_id] & bit) == 0:
            return
        if (cfg.encoder_y[y_id] & bit) == 0:
            return
        if (cfg.encoder_z[z_id] & bit) == 0:
            return
        id_n = np.array([x_id, y_id, z_id])
        rB = world_max - (id_n - min_i) * d
        rAP = body.A.T @ (body.r - rB)  # approximate: use body centre
        for prev_idx in range(body_idx):
            prev_name = body_list[prev_idx]
            prev_body = bodies[prev_name]
            if not (prev_body.exists and prev_body.contact):
                continue
            prev_bit = np.int64(1) << prev_body.ord
            if ((cfg.encoder_x[x_id] & prev_bit) and
                    (cfg.encoder_y[y_id] & prev_bit) and
                    (cfg.encoder_z[z_id] & prev_bit)):
                rBP = prev_body.A.T @ (rB - prev_body.r)
                indt, val, P, Q = contact_bisect(
                    body.r.copy(), rB.copy(), body, prev_body, cfg.tol)
                if indt == 1:
                    cfg.contact_occurred = True
                    _apply_force(body, rAP, prev_body, rBP, val, cfg.K)
                    if cfg.debug:
                        print(f"Contact t={t:.3f}: {body_name} ↔ {prev_name}  δ={val:.4f}")

    for xi in range(int(id_ini[0]), int(id_end[0]) + 1):
        for yi in range(int(id_ini[1]), int(id_end[1]) + 1):
            for zi in range(int(id_ini[2]), int(id_end[2]) + 1):
                rA = world_max - (np.array([xi, yi, zi]) - min_i) * d
                rAP = body.A.T @ (rA - body.r)

                if body.exists and body.shape_fn(rAP):
                    # Check 6 face neighbours
                    if zi < id_end[2]:
                        _check_neighbour(xi, yi, zi + 1)
                    if zi > id_ini[2]:
                        _check_neighbour(xi, yi, zi - 1)
                    if yi < id_end[1]:
                        _check_neighbour(xi, yi + 1, zi)
                    if yi > id_ini[1]:
                        _check_neighbour(xi, yi - 1, zi)
                    if xi < id_end[0]:
                        _check_neighbour(xi + 1, yi, zi)
                    if xi > id_ini[0]:
                        _check_neighbour(xi - 1, yi, zi)

                    # Record this body in encoders
                    cfg.encoder_x[xi] |= bit
                    cfg.encoder_y[yi] |= bit
                    cfg.encoder_z[zi] |= bit

                    # Propagate up binary tree (optional optimisation)
                    for arr in (cfg.encoder_x, cfg.encoder_y, cfg.encoder_z):
                        idx = [xi, yi, zi][
                            [cfg.encoder_x, cfg.encoder_y, cfg.encoder_z].index(arr)]
                        parent = idx // 2
                        while parent > 0 and not (arr[parent] & bit):
                            arr[parent] |= bit
                            parent //= 2
