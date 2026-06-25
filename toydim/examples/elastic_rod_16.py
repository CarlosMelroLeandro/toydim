"""
Elastic rod (16 nodes) — Python port of ElasticRod16_v02.m

System:
    Single flexible body C1 with 16 finite-element nodes in a chain.
    Nodes C101C..C116C at z = 1..16 (spacing 1 m).
    Fixed-frame nodes: C101C (idx=1) and C116C (idx=16) — both ends pinned.
    Stiffness: 10 000 N/m between adjacent nodes.
    Initial condition: all deltaP = 0 (straight rod, no perturbation).
    An optional axial perturbation is applied to the midpoint (C108C) to
    show spring oscillation.
"""

import numpy as np
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))

import matplotlib.pyplot as plt

from toydim.body   import RigidBody, BodyGeometry, FlexNode
from toydim.joint  import FixJoint
from toydim.system import MultibodySystem
from toydim.visualization import plot_constraint_error


def build_system(n_nodes: int = 16,
                 stiffness: float = 10.0,
                 perturb_node: str = 'C108C',
                 perturb_delta: np.ndarray | None = None) -> MultibodySystem:
    """Build an n-node elastic rod (chain topology) along the z-axis.

    Args:
        n_nodes: total number of nodes (default 16).
        stiffness: spring stiffness [N/m].
        perturb_node: name of the node to perturb initially.
        perturb_delta: initial deltaP for that node (in principal frame).
    """
    if perturb_delta is None:
        perturb_delta = np.zeros(3)

    node_names = [f'C1{100+i:02d}C' if i < 10 else f'C1{100+i}C'
                  for i in range(1, n_nodes + 1)]
    # Simpler: just use C1{i}C naming scheme
    node_names = [f'C{100+i}C' for i in range(1, n_nodes + 1)]

    fixed = {node_names[0], node_names[-1]}   # first and last pinned

    # Node positions along z
    positions = {name: np.array([0.0, 0.0, float(i)])
                 for i, name in enumerate(node_names, start=1)}

    # Chain neighbors
    def neighbors(i):
        nei = []
        if i > 0:          nei.append(node_names[i - 1])
        if i < n_nodes - 1: nei.append(node_names[i + 1])
        return nei

    # Build body (centre of mass + principal frame)
    center_mass = np.mean(list(positions.values()), axis=0)
    I3 = np.eye(3)
    JP_raw = np.zeros((3, 3))
    for pos in positions.values():
        dx = pos - center_mass
        JP_raw += np.dot(dx, dx) * I3 - np.outer(dx, dx)
    eigvals, V = np.linalg.eigh(JP_raw)
    xP = {name: V.T @ (pos - center_mass) for name, pos in positions.items()}

    sys_ = MultibodySystem()
    sys_.set_gravity([0.0, 0.0, 0.0])
    sys_.world.R_factor = 1e-15

    C1 = RigidBody(
        name='C1',
        geo=BodyGeometry(m=float(n_nodes), JP=np.diag(eigvals)),
        r=center_mass.copy(),
        p=np.array([1.0, 0.0, 0.0, 0.0]),
        r_d=np.zeros(3), wP=np.zeros(3),
        flexible=True, stiffness=stiffness,
    )
    C1.add_point('P1', np.zeros(3))

    for i, name in enumerate(node_names):
        delta0 = perturb_delta.copy() if name == perturb_node else np.zeros(3)
        C1.add_node(FlexNode(
            name=name, m=1.0, mu=1.0,
            xP=xP[name].copy(),
            neighbors=neighbors(i),
            fixed=(name in fixed),
            deltaP=delta0,
            omegaP=np.zeros(3), deltaP_d=np.zeros(3), omegaP_d=np.zeros(3),
        ))

    sys_.add_body(C1)
    sys_.add_joint(FixJoint(name='Fix', body_1='C1'))
    return sys_


def main():
    print("Building 16-node elastic rod …")
    # Axial perturbation at midpoint
    system = build_system(
        n_nodes=16,
        perturb_node='C108C',
        perturb_delta=np.array([0.05, 0.0, 0.0]),  # along principal-frame x (spring axis)
    )

    print("Integrating (t=0..5 s, dt=0.05) …")
    result = system.run(t_span=(0.0, 5.0), dt=0.05, rtol=1e-5, atol=1e-8)

    t = result['t']
    C1r = result['C1']
    free_nodes = [n for n in system.bodies['C1'].nodes
                  if not system.bodies['C1'].nodes[n].fixed]

    # Node global positions — YZ plane
    plt.figure(figsize=(8, 6))
    for nn in free_nodes:
        pos = C1r[nn]
        plt.plot(pos[:, 1], pos[:, 2], alpha=0.5)
    plt.xlabel('y'); plt.ylabel('z')
    plt.title('Elastic rod 16 — node trajectories (YZ)')

    # Midpoint x-oscillation (axial)
    mid = 'C108C'
    plt.figure()
    plt.plot(t, C1r[mid][:, 0])
    plt.xlabel('t [s]'); plt.ylabel('x [m]')
    plt.title(f'Elastic rod 16 — {mid} axial displacement')

    plot_constraint_error(result, title='Elastic rod 16 — Constraint error')

    print(f"Done.  Free nodes: {len(free_nodes)}")
    print(f"  {mid} x range: {C1r[mid][:,0].min():.5f} … {C1r[mid][:,0].max():.5f}")
    print(f"  Constraint error max: {result['err'].max():.2e}")
    plt.show()


if __name__ == '__main__':
    main()
