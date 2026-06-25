"""
Elastic surface (4×4 nodes) — Python port of ElasticSurface16Modes_v02.m

System:
    Single flexible body C1 with 16 nodes on a 4×4 grid.
    Node names: C{i}x{j} for i,j in 1..4, positions at (0, i*0.5, j*0.5).
    Fixed-frame node: C1x1 (corner, index=1).
    4-connected topology: each node connects to its grid neighbours.
    Stiffness: 10 000 N/m.
    Initial condition: deltaP = [0, 0, 0.01*j] (small z-perturbation per column).
"""

import numpy as np
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))

import matplotlib.pyplot as plt

from toydim.body   import RigidBody, BodyGeometry, FlexNode
from toydim.joint  import FixJoint
from toydim.system import MultibodySystem
from toydim.visualization import plot_constraint_error


def build_system(grid: int = 4,
                 spacing: float = 0.5,
                 stiffness: float = 10.0,
                 node_mass: float = 1.0) -> MultibodySystem:
    """Build a grid×grid elastic surface in the yz-plane.

    Fixed-frame node: corner (1,1).
    """
    node_names = {}
    positions  = {}
    for i in range(1, grid + 1):
        for j in range(1, grid + 1):
            name = f'C{i}x{j}'
            node_names[(i, j)] = name
            positions[name] = np.array([0.0, i * spacing, j * spacing])

    fixed = {node_names[(1, 1)]}

    def grid_neighbors(i, j):
        nei = []
        for di, dj in [(-1,0),(1,0),(0,-1),(0,1)]:
            ni, nj = i + di, j + dj
            if 1 <= ni <= grid and 1 <= nj <= grid:
                nei.append(node_names[(ni, nj)])
        return nei

    # Initial deltaP: [0, 0, 0.01*j]
    def init_delta(i, j):
        return np.array([0.0, 0.0, 0.01 * j])

    center_mass = np.mean(list(positions.values()), axis=0)
    I3 = np.eye(3)
    JP_raw = np.zeros((3, 3))
    for pos in positions.values():
        dx = pos - center_mass
        JP_raw += node_mass * (np.dot(dx, dx) * I3 - np.outer(dx, dx))
    eigvals, V = np.linalg.eigh(JP_raw)
    xP = {name: V.T @ (pos - center_mass) for name, pos in positions.items()}

    total_m = node_mass * grid * grid
    sys_ = MultibodySystem()
    sys_.set_gravity([0.0, 0.0, 0.0])
    sys_.world.R_factor = 1e-15

    C1 = RigidBody(
        name='C1',
        geo=BodyGeometry(m=total_m, JP=np.diag(eigvals)),
        r=center_mass.copy(),
        p=np.array([1.0, 0.0, 0.0, 0.0]),
        r_d=np.zeros(3), wP=np.zeros(3),
        flexible=True, stiffness=stiffness,
    )
    C1.add_point('P1', np.zeros(3))

    for i in range(1, grid + 1):
        for j in range(1, grid + 1):
            name = node_names[(i, j)]
            delta0 = np.zeros(3) if name in fixed else init_delta(i, j)
            C1.add_node(FlexNode(
                name=name, m=node_mass, mu=node_mass,
                xP=xP[name].copy(),
                neighbors=grid_neighbors(i, j),
                fixed=(name in fixed),
                deltaP=delta0,
                omegaP=np.zeros(3), deltaP_d=np.zeros(3), omegaP_d=np.zeros(3),
            ))

    sys_.add_body(C1)
    sys_.add_joint(FixJoint(name='Fix', body_1='C1'))
    return sys_


def main():
    print("Building 4×4 elastic surface …")
    system = build_system()

    print("Integrating (t=0..5 s, dt=0.05) …")
    result = system.run(t_span=(0.0, 5.0), dt=0.05, rtol=1e-5, atol=1e-8)

    t = result['t']
    C1r = result['C1']
    b   = system.bodies['C1']
    free_nodes = [n for n, nd in b.nodes.items() if not nd.fixed]

    # 3D snapshot of node positions at t_final
    from mpl_toolkits.mplot3d import Axes3D   # noqa: F401
    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')
    for name in free_nodes:
        pos = C1r[name]
        ax.plot(pos[:, 0], pos[:, 1], pos[:, 2], alpha=0.3)
    ax.set_xlabel('x'); ax.set_ylabel('y'); ax.set_zlabel('z')
    ax.set_title('Elastic surface — node trajectories')

    # z-displacement of corner C4x4 over time
    corner = 'C4x4'
    plt.figure()
    plt.plot(t, C1r[corner][:, 2])
    plt.xlabel('t [s]'); plt.ylabel('z [m]')
    plt.title(f'Elastic surface — {corner} z-position')

    plot_constraint_error(result, title='Elastic surface — Constraint error')

    print(f"Done.  Free nodes: {len(free_nodes)}")
    print(f"  {corner} z range: {C1r[corner][:,2].min():.5f} … {C1r[corner][:,2].max():.5f}")
    print(f"  Constraint error max: {result['err'].max():.2e}")
    plt.show()


if __name__ == '__main__':
    main()
