"""
MultibodySystem — rigid and flexible multibody dynamics.

Workflow:
    sys = MultibodySystem()
    sys.set_gravity([0, 0, -9.81])
    sys.add_body(body)
    sys.add_joint(joint)
    result = sys.run(t_span=(0, 10), dt=0.01)

State vector per rigid body (13 scalars):
    [r(3), p(4), r_d(3), wP(3)]

State vector per free flexible node (12 scalars, follows the body block):
    [deltaP(3), omegaP(3), deltaP_d(3), omegaP_d(3)]

Mass-matrix space (6 per body + 6 per free node):
    rigid:    [r_dd(3), alpha_P(3)]
    per node: [deltaP_dd(3), omegaP_dd(3)]
"""

from __future__ import annotations
from dataclasses import dataclass, field
from typing import Optional
import numpy as np
from scipy.integrate import solve_ivp

from typing import Callable
from .body import RigidBody, Motor
from .joint import Joint
from .math_utils import rotation_matrix, euler_local, skew
from .contact import ContactConfig, pic

_IDENTITY3 = np.eye(3)   # cached 3×3 identity, avoids repeated np.eye() calls

# ---------------------------------------------------------------------------
# Global simulation parameters
# ---------------------------------------------------------------------------

@dataclass
class WorldConfig:
    gravity:        np.ndarray = field(default_factory=lambda: np.zeros(3))
    alpha:          float = 5.0
    beta:           float = 5.0
    regularisation: bool  = True
    R_factor:       float = 1e-15
    elastic_net:    bool  = False
    flexible:       bool  = False
    FMN_contact:    bool  = False
    # Elastic-net potential: f(squared_distance_deviation, stiffness) → scalar
    potential:      Optional[Callable] = None   # default: lambda d, k: k/2 * d


# ---------------------------------------------------------------------------
# Main system class
# ---------------------------------------------------------------------------

class MultibodySystem:
    def __init__(self) -> None:
        self.world = WorldConfig()
        self.bodies:     dict[str, RigidBody] = {}
        self.body_list:  list[str]  = []
        self.joints:     dict[str, Joint] = {}
        self.joint_list: list[str]  = []
        self.contact_cfg: Optional[ContactConfig] = None

        self._msize:      int = 0
        self._state_size: int = 0

        self.motors:      dict[str, Motor] = {}
        self.motor_list:  list[str]  = []

        self.simulation:   dict = {}
        self.t_history:    np.ndarray = np.array([])
        self.err_history:  list[float] = []

    # ------------------------------------------------------------------
    # Configuration API
    # ------------------------------------------------------------------

    def set_gravity(self, g) -> None:
        self.world.gravity = np.asarray(g, dtype=float)

    def add_body(self, body: RigidBody) -> None:
        self.bodies[body.name] = body
        self.body_list.append(body.name)

    def add_joint(self, joint: Joint) -> None:
        self.joints[joint.name] = joint
        self.joint_list.append(joint.name)

    def add_motor(self, motor: Motor) -> None:
        self.motors[motor.name] = motor
        self.motor_list.append(motor.name)

    def setup_contact(self, delta: float, world_box,
                      K: float = 2e4, tol: float = 1e-3,
                      debug: bool = False) -> None:
        cfg = ContactConfig(
            delta=delta,
            world_box=np.asarray(world_box, dtype=float),
            K=K, tol=tol, debug=debug,
        )
        cfg.setup()
        self.contact_cfg = cfg
        self.world.FMN_contact = True

    # ------------------------------------------------------------------
    # Setup
    # ------------------------------------------------------------------

    def _setup(self) -> None:
        msize = 0
        state_size = 0

        for name in self.body_list:
            b = self.bodies[name]
            b.g = self.world.gravity.copy()
            b.index = msize
            msize += 6
            state_size += 13

            if b.flexible:
                self.world.flexible = True
                for node in b.nodes.values():
                    if not node.fixed:
                        node.y_index = msize
                        msize += 6
                        state_size += 12

        self._msize      = msize
        self._state_size = state_size

        # Build stiffness matrices and vectorisation caches after all y_indices are set
        for name in self.body_list:
            b = self.bodies[name]
            if b.flexible:
                self._build_stiffness(b)
                self._build_flex_cache(b)

    def _build_flex_cache(self, b: RigidBody) -> None:
        """Pre-allocate per-body arrays for vectorised flexible dynamics."""
        free = [nd for nd in b.nodes.values() if not nd.fixed]
        n = len(free)
        b._free_nodes  = free
        b._n_free      = n
        b._yn_arr      = np.array([nd.y_index for nd in free], dtype=int)
        b._mk_arr      = np.array([nd.m        for nd in free])
        b._muk_arr     = np.array([nd.mu       for nd in free])
        b._xP_mat      = np.array([nd.xP       for nd in free])   # (n,3)
        # Mutable work arrays — initialised from node state, updated in _unpack_state
        b._delta_mat   = np.array([nd.deltaP   for nd in free])   # (n,3)
        b._omega_mat   = np.array([nd.omegaP   for nd in free])
        b._deltad_mat  = np.array([nd.deltaP_d for nd in free])
        b._omegad_mat  = np.array([nd.omegaP_d for nd in free])
        b._bP_mat      = b._xP_mat + b._delta_mat                 # (n,3)
        b._node_state_start = None   # set in _unpack_state

    def _build_stiffness(self, b: RigidBody) -> None:
        """Assemble stiffness matrix G for flexible body b (size msize×msize)."""
        b.G = np.zeros((self._msize, self._msize))

        for node in b.nodes.values():
            if node.fixed:
                continue
            i = node.y_index
            Gii = np.zeros((3, 3))

            for nei_name in node.neighbors:
                nei = b.nodes[nei_name]
                dr = node.xP - nei.xP
                dr_norm2 = float(dr @ dr)
                Gij = b.stiffness * np.outer(dr, dr) / dr_norm2
                Gii += Gij

                if not nei.fixed:
                    j = nei.y_index
                    b.G[i:i+3, j:j+3] = -Gij

            b.G[i:i+3, i:i+3] = Gii

    # ------------------------------------------------------------------
    # State vector packing / unpacking
    # ------------------------------------------------------------------

    def _pack_state(self) -> np.ndarray:
        parts = []
        for name in self.body_list:
            b = self.bodies[name]
            parts.extend([b.r, b.p, b.r_d, b.wP])
            if b.flexible:
                n = b._n_free
                # interleaved layout: [d0,w0,dd0,wd0, d1,w1,dd1,wd1, ...]
                node_flat = np.empty(n * 12)
                node_flat[0::12] = b._delta_mat[:, 0];  node_flat[1::12]  = b._delta_mat[:, 1];  node_flat[2::12]  = b._delta_mat[:, 2]
                node_flat[3::12] = b._omega_mat[:, 0];  node_flat[4::12]  = b._omega_mat[:, 1];  node_flat[5::12]  = b._omega_mat[:, 2]
                node_flat[6::12] = b._deltad_mat[:, 0]; node_flat[7::12]  = b._deltad_mat[:, 1]; node_flat[8::12]  = b._deltad_mat[:, 2]
                node_flat[9::12] = b._omegad_mat[:, 0]; node_flat[10::12] = b._omegad_mat[:, 1]; node_flat[11::12] = b._omegad_mat[:, 2]
                parts.append(node_flat)
        return np.concatenate(parts)

    def _unpack_state(self, y: np.ndarray) -> None:
        pos = 0
        for name in self.body_list:
            b = self.bodies[name]
            b.r   = y[pos:pos+3]; pos += 3
            b.p   = y[pos:pos+4]; pos += 4
            b.r_d = y[pos:pos+3]; pos += 3
            b.wP  = y[pos:pos+3]; pos += 3
            if b.flexible:
                b._node_state_start = pos
                n = b._n_free
                raw = y[pos:pos + n * 12]   # flat view
                # Unpack interleaved layout into (n,3) matrices
                b._delta_mat[:, 0] = raw[0::12]; b._delta_mat[:, 1] = raw[1::12]; b._delta_mat[:, 2] = raw[2::12]
                b._omega_mat[:, 0] = raw[3::12]; b._omega_mat[:, 1] = raw[4::12]; b._omega_mat[:, 2] = raw[5::12]
                b._deltad_mat[:, 0]= raw[6::12]; b._deltad_mat[:, 1]= raw[7::12]; b._deltad_mat[:, 2]= raw[8::12]
                b._omegad_mat[:, 0]= raw[9::12]; b._omegad_mat[:, 1]= raw[10::12];b._omegad_mat[:, 2]= raw[11::12]
                # Sync individual node attributes (used by joints and output)
                for k, nd in enumerate(b._free_nodes):
                    nd.deltaP   = b._delta_mat[k]
                    nd.omegaP   = b._omega_mat[k]
                    nd.deltaP_d = b._deltad_mat[k]
                    nd.omegaP_d = b._omegad_mat[k]
                pos += n * 12

    # ------------------------------------------------------------------
    # ODE right-hand side
    # ------------------------------------------------------------------

    def derivatives(self, t: float, y: np.ndarray) -> np.ndarray:
        self._unpack_state(y)

        # --- 1. reset forces ---
        for name in self.body_list:
            b = self.bodies[name]
            b.n  = np.zeros(3)
            b.f  = np.zeros(3)
            b.Tf = np.zeros(3)
            b.delta_contact = 0.0
            if b.flexible:
                for node in b.nodes.values():
                    node.f = np.zeros(3)
                    node.n = np.zeros(3)

        # --- 2. update kinematics ---
        for name in self.body_list:
            b = self.bodies[name]
            b.p /= np.linalg.norm(b.p)
            b.A   = rotation_matrix(b.p)
            b.w   = b.A @ b.wP
            b.A_d = skew(b.w) @ b.A
            b.geo.J = b.A @ b.geo.JP @ b.A.T

            for pt in b.points.values():
                pt.sP   = b.A @ pt.sPp
                pt.rP   = b.r + pt.sP
                pt.sP_d = skew(b.w) @ pt.sP
                pt.rP_d = b.r_d + pt.sP_d

            for vec in b.vectors.values():
                vec.s   = b.A   @ vec.sP
                vec.s_d = b.A_d @ vec.sP

            b.f = b.g.copy()

            if b.flexible:
                # bP and rP updated lazily in the mass-matrix section (_bP_mat)
                pass

        # --- 3. contact detection ---
        if self.world.FMN_contact and self.contact_cfg is not None:
            cfg = self.contact_cfg
            cfg.reset_encoders()
            for i, name in enumerate(self.body_list):
                b = self.bodies[name]
                if b.exists and b.contact:
                    b.delta_contact = 0.0
                    pic(b, name, i, t, self.bodies, self.body_list, cfg)
                    b.f += b.Tf
                    for prev_name in self.body_list[:i]:
                        pb = self.bodies[prev_name]
                        pb.f += pb.Tf
                        pb.Tf = np.zeros(3)

        # --- 3b. elastic-network body-to-body springs (World.ElasticNet) ---
        if self.world.elastic_net:
            potential = self.world.potential or (lambda d, k: k / 2.0 * d)
            for name in self.body_list:
                b = self.bodies[name]
                if b.net_neighbors:
                    b.f = np.zeros(3)   # override gravity (MATLAB convention)
                    rA  = b.r
                    for nei_name, stiff, len2 in zip(
                            b.net_neighbors, b.net_stiffness, b.net_lengths):
                        rB  = self.bodies[nei_name].r
                        d   = rB - rA
                        dis = float(d @ d)
                        b.f += potential(dis - len2, stiff) * d / np.sqrt(dis)

        # --- 3c. motor forces (MATLAB convention: b.f += A @ (sPp + force_local)) ---
        for mname in self.motor_list:
            motor = self.motors[mname]
            b     = self.bodies[motor.body]
            sPp   = b.points[motor.point].sPp
            b.f  += b.A @ (sPp + motor.force)

        # --- 4. assemble mass matrix, force and velocity vectors ---
        _I3  = _IDENTITY3
        M    = np.zeros((self._msize, self._msize))
        gvec = np.zeros(self._msize)
        s    = np.zeros(self._msize)   # quadratic velocity (flexible only)
        q    = np.zeros(self._msize)   # generalised displacements (flexible)
        qd   = np.zeros(self._msize)   # generalised velocities

        for name in self.body_list:
            b   = self.bodies[name]
            idx = b.index
            wP  = b.wP

            np_term = skew(wP) @ b.geo.JP @ wP

            if b.flexible:
                A      = b.A
                AT     = A.T
                W      = skew(wP)
                WW     = W @ W
                W_AT   = W @ AT

                n       = b._n_free
                mk_arr  = b._mk_arr
                muk_arr = b._muk_arr
                yn_arr  = b._yn_arr
                xP_mat  = b._xP_mat

                # Current node positions in body frame and velocities
                bP  = xP_mat + b._delta_mat    # (n,3)
                Dv  = b._deltad_mat            # (n,3)
                b._bP_mat = bP

                # --- Vectorised body coupling terms ---
                mk_bP      = mk_arr[:, None] * bP       # (n,3)
                centroid_m = mk_bP.sum(0)               # (3,)

                # Mrr coupling: skew(centroid_m) as inline array
                c  = centroid_m
                Sc = np.array([[ 0.,   -c[2],  c[1]],
                               [ c[2],  0.,   -c[0]],
                               [-c[1],  c[0],  0.  ]])
                M1 = A  @ Sc
                M2 = Sc @ AT

                # M3 = sum_k(mk*(bPk⊗bPk - |bPk|²I)) + muk*I
                mk_bP_outer = mk_bP.T @ bP
                mk_bP_sq    = (mk_arr * (bP ** 2).sum(1)).sum()
                M3          = mk_bP_outer - mk_bP_sq * _I3 + muk_arr.sum() * _I3

                m_rr = mk_arr.sum()

                # Mrr block
                M[idx:idx+3,   idx:idx+3]   = m_rr * _I3
                M[idx:idx+3,   idx+3:idx+6] = -M1
                M[idx+3:idx+6, idx:idx+3]   = M2
                M[idx+3:idx+6, idx+3:idx+6] = M3

                # --- Build skew tensor S[k] = skew(bP[k]) for all nodes ---
                S = np.zeros((n, 3, 3))
                S[:, 0, 1] = -bP[:, 2]; S[:, 0, 2] =  bP[:, 1]
                S[:, 1, 0] =  bP[:, 2]; S[:, 1, 2] = -bP[:, 0]
                S[:, 2, 0] = -bP[:, 1]; S[:, 2, 1] =  bP[:, 0]

                # Vectorised quadratic velocities
                WW_bP   = (WW @ bP.T).T                        # (n,3): WW @ bPk for each k
                W_Dv    = (W  @ Dv.T).T                        # (n,3): W  @ dpdk (body-frame)
                W_AT_Dv = (W_AT @ Dv.T).T                      # (n,3): W  @ A.T @ dpdk (node s_trans)

                # Node translational quadratic velocity uses W @ A.T @ dpd (from global frame)
                s_trans = -(mk_arr[:, None] * WW_bP
                            + 2 * mk_arr[:, None] * W_AT_Dv)  # (n,3)

                # Body quadratic velocity (s1 and s2 use W @ dpd directly, not W @ A.T @ dpd)
                mk_Dv_sum = (mk_arr[:, None] * Dv).sum(0)
                s1 = -(A @ (WW @ centroid_m) + 2 * A @ (W @ mk_Dv_sum))
                WW_bP_mk = mk_arr[:, None] * WW_bP
                W_Dv_mk  = mk_arr[:, None] * W_Dv
                s2 = -(np.cross(bP, WW_bP_mk).sum(0)
                       + 2 * np.cross(bP, W_Dv_mk).sum(0))

                # Off-diagonal Mrf/Mfr blocks + q/qd/gvec (one loop, minimal ops)
                for k in range(n):
                    yn    = yn_arr[k]
                    mk_k  = mk_arr[k]
                    muk_k = muk_arr[k]
                    Sk    = S[k]
                    M[idx:idx+3,   yn:yn+3]   = mk_k  * A
                    M[idx+3:idx+6, yn:yn+3]   = mk_k  * Sk
                    M[idx+3:idx+6, yn+3:yn+6] = muk_k * _I3
                    M[yn:yn+3,   idx:idx+3]   = mk_k  * AT
                    M[yn:yn+3,   idx+3:idx+6] = -mk_k * Sk
                    M[yn+3:yn+6, idx+3:idx+6] = muk_k * _I3
                    M[yn:yn+3,   yn:yn+3]     = mk_k  * _I3
                    M[yn+3:yn+6, yn+3:yn+6]   = muk_k * _I3
                    q[yn:yn+3]    = b._delta_mat[k]
                    q[yn+3:yn+6]  = b._omega_mat[k]
                    qd[yn:yn+3]   = b._deltad_mat[k]
                    qd[yn+3:yn+6] = b._omegad_mat[k]
                    gvec[yn+3:yn+6] = np_term
                    s[yn:yn+3]    = s_trans[k]

                # Body external forces and state
                gvec[idx:idx+3]   = b.f
                gvec[idx+3:idx+6] = b.n + np_term
                q[idx:idx+3]      = b.r
                q[idx+3:idx+6]    = b.wP
                qd[idx:idx+3]     = b.r_d
                qd[idx+3:idx+6]   = b.wP
                s[idx:idx+3]      = s1
                s[idx+3:idx+6]    = s2

            else:
                # Standard rigid body
                M[idx:idx+3,   idx:idx+3]   = b.geo.m * _I3
                M[idx+3:idx+6, idx+3:idx+6] = b.geo.JP

                gvec[idx:idx+3]   = b.geo.m * b.f
                gvec[idx+3:idx+6] = b.n + np_term

                qd[idx:idx+3]   = b.r_d
                qd[idx+3:idx+6] = wP

        # Stiffness contribution: g_eff = gvec + s - G*q
        g_eff = gvec + s if self.world.flexible else gvec
        if self.world.flexible:
            for name in self.body_list:
                b = self.bodies[name]
                if b.flexible and b.G.size > 0:
                    g_eff -= b.G @ q

        # --- 5. joints: build Jacobian D, constraint Φ, and γ ---
        njoints = len(self.joint_list)
        if njoints > 0:
            nlines = sum(self.joints[jn].numlin for jn in self.joint_list)
            for jn in self.joint_list:
                self.joints[jn].update(self.bodies)

            D     = np.zeros((nlines, self._msize))
            Phi   = np.zeros(nlines)
            gamma = np.zeros(nlines)

            row = 0
            for jn in self.joint_list:
                j  = self.joints[jn]
                nl = j.numlin
                b1_idx = self.bodies[j.body_1].index

                D[row:row+nl, b1_idx:b1_idx+6] = j.Di
                if j.body_2 is not None:
                    b2_idx = self.bodies[j.body_2].index
                    D[row:row+nl, b2_idx:b2_idx+6] = j.Dj

                Phi[row:row+nl]   = j.constr
                gamma[row:row+nl] = j.f
                row += nl

            self.err_history.append(float(np.linalg.norm(Phi)))

            Phid   = D @ qd
            gamma -= 2.0 * self.world.alpha * Phid + self.world.beta**2 * Phi

            sz  = self._msize + nlines
            Z   = np.zeros((sz, sz))
            Z[:self._msize, :self._msize] = M
            Z[:self._msize, self._msize:] = D.T
            Z[self._msize:, :self._msize] = D
            F = np.empty(sz)
            F[:self._msize] = g_eff
            F[self._msize:] = gamma
        else:
            Z = M
            F = g_eff

        # --- 6. solve for accelerations ---
        if self.world.regularisation:
            ZtZ   = Z.T @ Z
            q_dd  = np.linalg.solve(
                self.world.R_factor * np.eye(len(ZtZ)) + ZtZ,
                Z.T @ F,
            )
        else:
            q_dd = np.linalg.solve(Z, F)

        # --- 7. extract accelerations and build dy/dt ---
        out = np.empty(self._state_size)
        pos = 0
        for name in self.body_list:
            b   = self.bodies[name]
            idx = b.index

            b.r_dd = q_dd[idx:idx+3]
            b.w_d  = q_dd[idx+3:idx+6]
            b.p_d  = 0.5 * euler_local(b.p).T @ b.wP

            out[pos:pos+3]  = b.r_d;   pos += 3
            out[pos:pos+4]  = b.p_d;   pos += 4
            out[pos:pos+3]  = b.r_dd;  pos += 3
            out[pos:pos+3]  = b.w_d;   pos += 3

            if b.flexible:
                yn_arr = b._yn_arr
                for k in range(b._n_free):
                    yn = yn_arr[k]
                    out[pos:pos+3]  = b._deltad_mat[k];  pos += 3
                    out[pos:pos+3]  = b._omegad_mat[k];  pos += 3
                    out[pos:pos+3]  = q_dd[yn:yn+3];     pos += 3
                    out[pos:pos+3]  = q_dd[yn+3:yn+6];   pos += 3

        return out

    # ------------------------------------------------------------------
    # Simulation runner
    # ------------------------------------------------------------------

    def run(self,
            t_span: tuple[float, float],
            dt: float,
            rtol: float = 1e-5,
            atol: float = 1e-8,
            method: str = 'RK45') -> dict:
        """Integrate and return trajectory data.

        Returns:
            result['t']                    — time array (N,)
            result[body_name]['r']         — CoM position (N,3)
            result[body_name]['vel']       — CoM velocity (N,3)
            result[body_name][point_name]  — global point position (N,3)
            result[body_name][node_name]   — global node position (N,3)
            result['err']                  — constraint error (N,)
        """
        self._setup()
        self.err_history = []
        self._init_simulation()
        y0 = self._pack_state()

        t_eval = np.arange(t_span[0], t_span[1] + dt * 0.5, dt)

        sol = solve_ivp(
            self.derivatives,
            t_span,
            y0,
            method=method,
            t_eval=t_eval,
            rtol=rtol,
            atol=atol,
            dense_output=False,
        )

        if not sol.success:
            raise RuntimeError(f"Integration failed: {sol.message}")

        for i in range(len(sol.t)):
            self._unpack_state(sol.y[:, i])
            for name in self.body_list:
                b = self.bodies[name]
                b.A = rotation_matrix(b.p)
                b.w = b.A @ b.wP
                for pt in b.points.values():
                    pt.sP = b.A @ pt.sPp
                    pt.rP = b.r + pt.sP

                sim = self.simulation[name]
                sim['r'].append(b.r.copy())
                sim['vel'].append(b.r_d.copy())
                for pname, pt in b.points.items():
                    sim[pname].append(pt.rP.copy())

                if b.flexible:
                    bP_mat = b._xP_mat + b._delta_mat   # (n,3)
                    rP_mat = b.r[None, :] + (b.A @ bP_mat.T).T   # (n,3)
                    for k, nd in enumerate(b._free_nodes):
                        sim[nd.name].append(rP_mat[k].copy())

        result: dict = {'t': sol.t, 'err': np.array(self.err_history)}
        for name in self.body_list:
            d = {}
            for key, val in self.simulation[name].items():
                d[key] = np.array(val)
            result[name] = d
        return result

    def _init_simulation(self) -> None:
        self.simulation = {}
        for name in self.body_list:
            b = self.bodies[name]
            entry = {
                'r':   [],
                'vel': [],
                **{pname: [] for pname in b.points},
            }
            if b.flexible:
                for node in b.nodes.values():
                    if not node.fixed:
                        entry[node.name] = []
            self.simulation[name] = entry
