"""
Slider-Crank — Python port of Slieder_Crank_v01.m

Topology:
    Ground (fixed) --[Rev2:P1,V0,V1,V2]--> C1 (crank)
                   --[Rev2:P2,V0,V1,V2]--> C2 (connecting rod)
                   --[Rev2:P3,V0,V1,V2]--> C3 (slider)
    C3 constrained to slide along y-axis via FixSlide joint.

Motor 'Chank': applies force [0,0,0.001] in C1's local frame at point P2.

All initial conditions pre-computed to satisfy the constraint equations
at an intermediate crank angle (copied from MATLAB example).
Note: MATLAB packs global w in the state vector at t=0; for x-axis rotations
wP = w (unchanged) so the values are used directly.
"""

import numpy as np
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))

import matplotlib.pyplot as plt

from toydim.body   import RigidBody, BodyGeometry, Motor
from toydim.joint  import FixJoint, RevoluteJoint2, FixSlideJoint
from toydim.system import MultibodySystem
from toydim.visualization import plot_trajectories, plot_constraint_error


def _rod_JP(m, h, r):
    return np.diag([
        m * (3*r**2 + h**2) / 12.0,
        m * r**2 / 2.0,
        m * (3*r**2 + h**2) / 12.0,
    ])


def build_system() -> MultibodySystem:
    sys_ = MultibodySystem()
    sys_.set_gravity([0.0, 0.0, 0.0])
    sys_.world.alpha    = 5.0
    sys_.world.beta     = 5.0
    sys_.world.R_factor = 1e-15

    # -----------------------------------------------------------------------
    # Ground
    # -----------------------------------------------------------------------
    ground = RigidBody(
        name='Ground',
        geo=BodyGeometry(m=1.0, JP=np.eye(3)),
        r=np.zeros(3), p=np.array([1.0, 0.0, 0.0, 0.0]),
        r_d=np.zeros(3), wP=np.zeros(3),
    )
    ground.add_point('P1', np.array([0.0,  0.5, 0.0]))
    ground.add_point('A',  np.array([0.0,  5.0, 0.0]))
    ground.add_vector('V0', np.array([1.0, 0.0, 0.0]))
    ground.add_vector('V1', np.array([0.0, 1.0, 0.0]))
    ground.add_vector('V2', np.array([0.0, 0.0, 1.0]))

    # -----------------------------------------------------------------------
    # C1 — crank (rod, h=1, r=1)
    # -----------------------------------------------------------------------
    C1 = RigidBody(
        name='C1',
        geo=BodyGeometry(m=1.0, JP=_rod_JP(1.0, 1.0, 1.0)),
        r=np.array([0.0,  0.5697, -0.4951]),
        p=np.array([-0.7548, 0.6560, 0.0, 0.0]),
        r_d=np.array([0.0, 0.1330, 0.0187]),
        wP=np.array([0.2686, 0.0, 0.0]),    # == w for x-axis rotation
    )
    C1.add_point('P1', np.array([0.0, -0.5, 0.0]))
    C1.add_point('P2', np.array([0.0,  0.5, 0.0]))
    C1.add_vector('V0', np.array([1.0, 0.0, 0.0]))
    C1.add_vector('V1', np.array([0.0, 1.0, 0.0]))
    C1.add_vector('V2', np.array([0.0, 0.0, 1.0]))

    # -----------------------------------------------------------------------
    # C2 — connecting rod (h=5, r=1)
    # -----------------------------------------------------------------------
    C2 = RigidBody(
        name='C2',
        geo=BodyGeometry(m=1.0, JP=_rod_JP(1.0, 5.0, 1.0)),
        r=np.array([0.0,  3.0898, -0.4951]),
        p=np.array([0.9950, 0.0995, 0.0, 0.0]),
        r_d=np.array([0.0, 0.2698, 0.0187]),
        wP=np.array([-0.0076, 0.0, 0.0]),
    )
    C2.add_point('P2', np.array([0.0, -2.5, 0.0]))
    C2.add_point('P3', np.array([0.0,  2.5, 0.0]))
    C2.add_vector('V0', np.array([1.0, 0.0, 0.0]))
    C2.add_vector('V1', np.array([0.0, 1.0, 0.0]))
    C2.add_vector('V2', np.array([0.0, 0.0, 1.0]))

    # -----------------------------------------------------------------------
    # C3 — slider
    # -----------------------------------------------------------------------
    C3 = RigidBody(
        name='C3',
        geo=BodyGeometry(m=3.0, JP=_rod_JP(3.0, 1.0, 1.0)),
        r=np.array([0.0, 6.0403, 0.0]),
        p=np.array([1.0, 0.0, 0.0, 0.0]),
        r_d=np.array([0.0, 0.2735, 0.0]),
        wP=np.zeros(3),
    )
    C3.add_point('P3', np.array([0.0, -0.5, 0.0]))
    C3.add_point('A',  np.array([0.0,  1.0, 0.0]))
    C3.add_vector('V0', np.array([-1.0,  0.0,  0.0]))
    C3.add_vector('V1', np.array([ 0.0, -1.0,  0.0]))
    C3.add_vector('V2', np.array([ 0.0,  0.0, -1.0]))

    for b in [ground, C1, C2, C3]:
        sys_.add_body(b)

    # -----------------------------------------------------------------------
    # Joints
    # -----------------------------------------------------------------------
    sys_.add_joint(FixJoint(name='Fix', body_1='Ground'))
    sys_.add_joint(RevoluteJoint2(name='J1',
                                  body_1='Ground', body_2='C1',
                                  point='P1',
                                  vector1='V0', vector11='V1', vector12='V2'))
    sys_.add_joint(RevoluteJoint2(name='J2',
                                  body_1='C1', body_2='C2',
                                  point='P2',
                                  vector1='V0', vector11='V1', vector12='V2'))
    sys_.add_joint(RevoluteJoint2(name='J3',
                                  body_1='C2', body_2='C3',
                                  point='P3',
                                  vector1='V0', vector11='V1', vector12='V2'))
    sys_.add_joint(FixSlideJoint(name='Slide', body_1='C3'))

    # -----------------------------------------------------------------------
    # Motor — small driving force on C1 at P2
    # -----------------------------------------------------------------------
    sys_.add_motor(Motor(
        name='Chank', body='C1', point='P2',
        force=np.array([0.0, 0.0, 0.001]),
    ))

    return sys_


def main():
    print("Building system …")
    system = build_system()

    print("Integrating (t=0..5 s, dt=0.001) …")
    result = system.run(t_span=(0.0, 5.0), dt=0.001, rtol=1e-5, atol=1e-8)

    bodies = ['Ground', 'C1', 'C2', 'C3']
    print("Done.  Plotting …")
    plot_trajectories(result, bodies, title='Slider-Crank — CoM trajectories')
    plot_constraint_error(result, title='Slider-Crank — Constraint error')

    # Slider y-position
    t = result['t']
    slider_y = result['C3']['r'][:, 1]
    plt.figure()
    plt.plot(t, slider_y)
    plt.xlabel('t [s]'); plt.ylabel('y [m]')
    plt.title('Slider-Crank — slider y-position')

    # Slider y-velocity
    slider_vy = result['C3']['vel'][:, 1]
    plt.figure()
    plt.plot(t, slider_vy)
    plt.xlabel('t [s]'); plt.ylabel('vy [m/s]')
    plt.title('Slider-Crank — slider y-velocity')

    print(f"Slider final y: {slider_y[-1]:.4f} m")
    print(f"Constraint error max: {result['err'].max():.2e}")
    plt.show()


if __name__ == '__main__':
    main()
