"""
Harmonic chain — Python port of Harmonic4Obj_v01.m

System:
    5 rigid bodies (C1..C5) connected by body-to-body springs (ElasticNet).
    C1 and C5 are fixed (FixJoint). C4 starts displaced from equilibrium.

    Chain: C1 — C2 — C3 — C4 — C5
    Spring stiffness (per link, asymmetric):
        C1-C2: k=100, L₀²=1
        C2-C3: k=10,  L₀²=1
        C3-C4: k=1,   L₀²=1
        C4-C5: k=0.1, L₀²=1

    Equilibrium positions: y = [1, 2, 3, 4, 5]; C4 starts at y=4.1 (displaced).

Potential: F = k/2 * (|d|² - L₀²) * d/|d|   (MATLAB convention)
"""

import numpy as np
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))

import matplotlib.pyplot as plt

from toydim.body   import RigidBody, BodyGeometry
from toydim.joint  import FixJoint
from toydim.system import MultibodySystem
from toydim.visualization import plot_constraint_error


def build_system() -> MultibodySystem:
    sys_ = MultibodySystem()
    sys_.set_gravity([0.0, 0.0, 0.0])
    sys_.world.alpha       = 5.0
    sys_.world.beta        = 5.0
    sys_.world.R_factor    = 1e-15
    sys_.world.elastic_net = True
    sys_.world.potential   = lambda d, k: k / 2.0 * d   # MATLAB default

    # Body positions: y = 1..5, C4 offset to 4.1
    positions = {
        'C1': np.array([0.0, 1.0, 0.0]),
        'C2': np.array([0.0, 2.0, 0.0]),
        'C3': np.array([0.0, 3.0, 0.0]),
        'C4': np.array([0.0, 4.1, 0.0]),   # displaced
        'C5': np.array([0.0, 5.0, 0.0]),
    }
    # Elastic network topology (each body lists its springs)
    net = {
        'C1': dict(neighbors=['C2'],        stiffness=[100.0], lengths=[1.0]),
        'C2': dict(neighbors=['C1', 'C3'],  stiffness=[100.0, 10.0], lengths=[1.0, 1.0]),
        'C3': dict(neighbors=['C2', 'C4'],  stiffness=[10.0,  1.0],  lengths=[1.0, 1.0]),
        'C4': dict(neighbors=['C3', 'C5'],  stiffness=[1.0,   0.1],  lengths=[1.0, 1.0]),
        'C5': dict(neighbors=['C4'],        stiffness=[0.1],          lengths=[1.0]),
    }

    for name, pos in positions.items():
        b = RigidBody(
            name=name,
            geo=BodyGeometry(m=1.0, JP=np.eye(3)),
            r=pos.copy(),
            p=np.array([1.0, 0.0, 0.0, 0.0]),
            r_d=np.zeros(3), wP=np.zeros(3),
            net_neighbors=net[name]['neighbors'],
            net_stiffness=net[name]['stiffness'],
            net_lengths=net[name]['lengths'],
        )
        sys_.add_body(b)

    sys_.add_joint(FixJoint(name='Fix1', body_1='C1'))
    sys_.add_joint(FixJoint(name='Fix2', body_1='C5'))

    return sys_


def main():
    print("Building system …")
    system = build_system()

    print("Integrating (t=0..30 s, dt=0.001) …")
    result = system.run(t_span=(0.0, 30.0), dt=0.001, rtol=1e-5, atol=1e-8)

    t = result['t']
    bodies = ['C1', 'C2', 'C3', 'C4', 'C5']

    # y-position vs time
    plt.figure(figsize=(10, 5))
    for name in bodies:
        plt.plot(t, result[name]['r'][:, 1], label=name)
    plt.xlabel('t [s]'); plt.ylabel('y [m]')
    plt.title('Harmonic chain — body y-positions')
    plt.legend()

    # y-velocity vs time
    plt.figure(figsize=(10, 5))
    for name in bodies:
        plt.plot(t, result[name]['vel'][:, 1], label=name)
    plt.xlabel('t [s]'); plt.ylabel('vy [m/s]')
    plt.title('Harmonic chain — body y-velocities')
    plt.legend()

    plot_constraint_error(result, title='Harmonic chain — Constraint error')

    print("Done.")
    for name in ['C2', 'C3', 'C4']:
        y_vals = result[name]['r'][:, 1]
        print(f"  {name} y range: {y_vals.min():.4f} … {y_vals.max():.4f}")
    plt.show()


if __name__ == '__main__':
    main()
