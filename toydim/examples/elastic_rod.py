"""
Elastic rod — Python port of ElasticRod3_v01.m

System:
    Single flexible body C1 with 3 finite-element nodes in a chain:
        C101C — fixed-frame node at z=0.5  (excluded from ODE state)
        C102C — free node at z=1.0
        C103C — free node at z=1.5

    Spring topology (axial, rank-1): C101C — C102C — C103C
    Body stiffness: 10 000 N/m
    Gravity: zero
    Fix joint holds the body reference frame in place.

Initial conditions (MATLAB-compatible):
    C103C: transverse perturbation deltaP=[0, 0.1, 0.01] in principal frame
           → no axial spring force → constant (tests infrastructure)
    Axial variant (extra plot): C103C deltaP=[0.1, 0, 0] along spring axis
           → shows spring oscillation with period 2π/sqrt(k/m)
"""

import numpy as np
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))

import matplotlib.pyplot as plt

from toydim.body   import RigidBody, BodyGeometry, FlexNode
from toydim.joint  import FixJoint
from toydim.system import MultibodySystem
from toydim.visualization import plot_constraint_error


def _make_system(deltaP_C103C: np.ndarray) -> MultibodySystem:
    """Build the 3-node elastic rod system with a given initial C103C displacement."""
    node_positions = {
        'C101C': np.array([0.0, 0.0, 0.5]),
        'C102C': np.array([0.0, 0.0, 1.0]),
        'C103C': np.array([0.0, 0.0, 1.5]),
    }
    center_mass = np.mean(list(node_positions.values()), axis=0)  # [0, 0, 1.0]

    # Inertia tensor → principal frame
    I3 = np.eye(3)
    JP_raw = np.zeros((3, 3))
    for x0 in node_positions.values():
        dx = x0 - center_mass
        JP_raw += np.dot(dx, dx) * I3 - np.outer(dx, dx)
    eigvals, V = np.linalg.eigh(JP_raw)     # ascending eigenvalues

    # Equilibrium positions in body principal frame
    xP = {name: V.T @ (pos - center_mass) for name, pos in node_positions.items()}

    neighbors = {
        'C101C': ['C102C'],
        'C102C': ['C103C', 'C101C'],
        'C103C': ['C102C'],
    }

    sys_ = MultibodySystem()
    sys_.set_gravity([0.0, 0.0, 0.0])
    sys_.world.alpha    = 5.0
    sys_.world.beta     = 5.0
    sys_.world.R_factor = 1e-15

    C1 = RigidBody(
        name='C1',
        geo=BodyGeometry(m=3.0, JP=np.diag(eigvals)),
        r=center_mass.copy(),
        p=np.array([1.0, 0.0, 0.0, 0.0]),
        r_d=np.zeros(3), wP=np.zeros(3),
        flexible=True, stiffness=10000.0,
    )
    C1.add_point('P1', np.zeros(3))
    C1.add_vector('V1', np.array([1.0, 0.0, 0.0]))

    for node_name in ['C101C', 'C102C', 'C103C']:
        delta0 = deltaP_C103C.copy() if node_name == 'C103C' else np.zeros(3)
        C1.add_node(FlexNode(
            name=node_name,
            m=1.0, mu=1.0,
            xP=xP[node_name].copy(),
            neighbors=neighbors[node_name],
            fixed=(node_name == 'C101C'),
            deltaP=delta0,
            omegaP=np.zeros(3), deltaP_d=np.zeros(3), omegaP_d=np.zeros(3),
        ))

    sys_.add_body(C1)
    sys_.add_joint(FixJoint(name='Fix', body_1='C1'))
    return sys_


def main():
    # -----------------------------------------------------------------------
    # Case 1 — MATLAB-compatible: transverse perturbation
    # -----------------------------------------------------------------------
    print("Case 1: transverse perturbation (MATLAB-compatible) …")
    sys1 = _make_system(np.array([0.0, 0.1, 0.01]))
    res1 = sys1.run(t_span=(0.0, 10.0), dt=0.01, rtol=1e-5, atol=1e-8)
    t1 = res1['t']
    C1r1 = res1['C1']

    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    fig.suptitle('Elastic rod — node global positions (transverse perturbation)')
    for nn, col in [('C102C', 'C0'), ('C103C', 'C1')]:
        pos = C1r1[nn]
        axes[0].plot(pos[:, 1], pos[:, 2], color=col, label=nn)
        axes[1].plot(pos[:, 0], pos[:, 2], color=col, label=nn)
        axes[2].plot(pos[:, 0], pos[:, 1], color=col, label=nn)
    for ax, xl, yl in zip(axes, ['y','x','x'], ['z','z','y']):
        ax.set_xlabel(xl); ax.set_ylabel(yl); ax.legend()
    plt.tight_layout()

    plot_constraint_error(res1, title='Elastic rod — constraint error (transverse)')

    print(f"  C1 CoM stays fixed: {C1r1['r'][-1]}")
    print(f"  C103C final global pos: {C1r1['C103C'][-1]}")
    print(f"  Constraint error max: {res1['err'].max():.2e}")

    # -----------------------------------------------------------------------
    # Case 2 — Axial perturbation: shows spring oscillation
    # -----------------------------------------------------------------------
    print("\nCase 2: axial perturbation (spring oscillation) …")
    sys2 = _make_system(np.array([0.1, 0.0, 0.0]))   # along principal-frame x-axis
    res2 = sys2.run(t_span=(0.0, 0.5), dt=0.001, rtol=1e-8, atol=1e-10)
    t2 = res2['t']
    C1r2 = res2['C1']

    c103x = C1r2['C103C'][:, 0]   # x-position in global (= spring direction)
    c102x = C1r2['C102C'][:, 0]

    fig2, ax2 = plt.subplots(figsize=(9, 4))
    ax2.plot(t2, c103x, label='C103C x')
    ax2.plot(t2, c102x, label='C102C x')
    ax2.set_xlabel('t [s]'); ax2.set_ylabel('x position')
    ax2.set_title('Elastic rod — axial spring oscillation')
    ax2.legend()

    omega = np.sqrt(10000.0)
    T = 2 * np.pi / omega
    print(f"  Analytical uncoupled period: {T:.5f} s")
    print(f"  C103C x range: {c103x.min():.4f} … {c103x.max():.4f}")
    print(f"  Constraint error max: {res2['err'].max():.2e}")

    plt.show()


if __name__ == '__main__':
    main()
