"""
3 rods linked by 3 revolute joints — Python port of Rrods3Revel2_v01.m

System:
    Ground (fixed) --[Rev:P1,V1]--> C1 --[Rev:P2,V2]--> C2 --[Rev:P3,V3]--> C3

All revolute axes along local-x direction [1, 0, 0].
Each rod: mass=1 kg, length=1 m, radius=1 m.
Gravity: [0, 0, -0.00981] m/s².
"""

import numpy as np
import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))

from toydim.body  import RigidBody, BodyGeometry
from toydim.joint import FixJoint, RevoluteJoint
from toydim.system import MultibodySystem
from toydim.visualization import (plot_trajectories, plot_velocities,
                                   plot_constraint_error)


def rod_JP(m: float, h: float, r: float) -> np.ndarray:
    return np.diag([
        m * (3 * r**2 + h**2) / 12.0,
        m * r**2 / 2.0,
        m * (3 * r**2 + h**2) / 12.0,
    ])


def build_system() -> MultibodySystem:
    sys_ = MultibodySystem()
    sys_.set_gravity([0.0, 0.0, -0.00981])
    sys_.world.alpha = 5.0
    sys_.world.beta  = 5.0
    sys_.world.R_factor = 1e-15

    # -----------------------------------------------------------------------
    # Bodies
    # -----------------------------------------------------------------------

    ground = RigidBody(
        name='Ground',
        geo=BodyGeometry(m=1.0, JP=np.eye(3)),
        r=np.array([0.0, 0.0, 0.0]),
        p=np.array([1.0, 0.0, 0.0, 0.0]),
        r_d=np.zeros(3), wP=np.zeros(3),
    )
    ground.add_point('P1', np.array([0.0,  0.5, 0.0]))
    ground.add_vector('V1', np.array([1.0,  0.0, 0.0]))

    C1 = RigidBody(
        name='C1',
        geo=BodyGeometry(m=1.0, JP=rod_JP(1.0, 1.0, 1.0)),
        r=np.array([0.0, 1.0, 0.0]),
        p=np.array([1.0, 0.0, 0.0, 0.0]),
        r_d=np.zeros(3), wP=np.zeros(3),
    )
    C1.add_point('P1', np.array([0.0, -0.5, 0.0]))
    C1.add_point('P2', np.array([0.0,  0.5, 0.0]))
    C1.add_vector('V1', np.array([1.0,  0.0, 0.0]))
    C1.add_vector('V2', np.array([1.0,  0.0, 0.0]))

    C2 = RigidBody(
        name='C2',
        geo=BodyGeometry(m=1.0, JP=rod_JP(1.0, 1.0, 1.0)),
        r=np.array([0.0, 2.0, 0.0]),
        p=np.array([1.0, 0.0, 0.0, 0.0]),
        r_d=np.zeros(3), wP=np.zeros(3),
    )
    C2.add_point('P2', np.array([0.0, -0.5, 0.0]))
    C2.add_point('P3', np.array([0.0,  0.5, 0.0]))
    C2.add_vector('V2', np.array([1.0,  0.0, 0.0]))
    C2.add_vector('V3', np.array([1.0,  0.0, 0.0]))

    C3 = RigidBody(
        name='C3',
        geo=BodyGeometry(m=1.0, JP=rod_JP(1.0, 1.0, 1.0)),
        r=np.array([0.0, 3.0, 0.0]),
        p=np.array([1.0, 0.0, 0.0, 0.0]),
        r_d=np.zeros(3), wP=np.zeros(3),
    )
    C3.add_point('P3', np.array([0.0, -0.5, 0.0]))
    C3.add_point('P4', np.array([0.0,  0.5, 0.0]))
    C3.add_vector('V3', np.array([1.0,  0.0, 0.0]))

    for b in [ground, C1, C2, C3]:
        sys_.add_body(b)

    # -----------------------------------------------------------------------
    # Joints
    # -----------------------------------------------------------------------
    sys_.add_joint(FixJoint(name='Fix', body_1='Ground'))
    sys_.add_joint(RevoluteJoint(name='J1', body_1='Ground', body_2='C1',
                                 point='P1', vector='V1'))
    sys_.add_joint(RevoluteJoint(name='J2', body_1='C1', body_2='C2',
                                 point='P2', vector='V2'))
    sys_.add_joint(RevoluteJoint(name='J3', body_1='C2', body_2='C3',
                                 point='P3', vector='V3'))

    return sys_


def main():
    print("Building system …")
    system = build_system()

    print("Integrating (t=0..10 s, dt=0.01) …")
    result = system.run(t_span=(0.0, 10.0), dt=0.01, rtol=1e-5, atol=1e-8)

    bodies = ['Ground', 'C1', 'C2', 'C3']
    print("Done.  Plotting …")
    plot_trajectories(result, bodies, title="Revolute chain — CoM trajectories")
    plot_velocities(result, bodies, title="Revolute chain — Speed")
    plot_constraint_error(result, title="Revolute chain — Constraint error")


if __name__ == '__main__':
    main()
