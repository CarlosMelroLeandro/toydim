"""
Elastic block (4×4×2 nodes) — Python port of ElasticBlock32Modes_v01.m

System:
    Single flexible body C1 with 32 nodes (two 4×4 layers).
    Layer C: nodes C{i}x{j} at x=0,  y=i*0.5, z=j*0.5
    Layer R: nodes R{i}x{j} at x=0.5,y=i*0.5, z=j*0.5
    Fixed-frame node: C1x1 (corner of layer C, first node overall).
    Topology: 4-connected within each layer + cross-layer (Cij↔Rij).
    Stiffness: 10 000 N/m.
    Initial condition:
        C4x4 and R1x1..R1x4: deltaP = [0, 0.1, 0.1]  (corner perturbation)
        all others: deltaP = 0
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
    """Build a 2-layer (grid×grid) elastic block."""
    c_names = {}   # layer C
    r_names = {}   # layer R
    positions: dict[str, np.ndarray] = {}

    for i in range(1, grid + 1):
        for j in range(1, grid + 1):
            cn = f'C{i}x{j}'
            rn = f'R{i}x{j}'
            c_names[(i, j)] = cn
            r_names[(i, j)] = rn
            positions[cn] = np.array([0.0,       i * spacing, j * spacing])
            positions[rn] = np.array([spacing,   i * spacing, j * spacing])

    fixed = {c_names[(1, 1)]}   # corner of layer C

    def layer_neighbors(names_dict, i, j):
        nei = []
        for di, dj in [(-1,0),(1,0),(0,-1),(0,1)]:
            ni, nj = i + di, j + dj
            if 1 <= ni <= grid and 1 <= nj <= grid:
                nei.append(names_dict[(ni, nj)])
        return nei

    def neighbors(i, j, layer):
        if layer == 'C':
            same, other = c_names, r_names
        else:
            same, other = r_names, c_names
        nei  = layer_neighbors(same, i, j)
        nei += [other[(i, j)]]     # cross-layer
        return nei

    # Initial deltaP
    perturbed_c = {c_names[(grid, grid)]}
    perturbed_r = {r_names[(1, j)] for j in range(1, grid + 1)}

    def init_delta(name):
        if name in perturbed_c or name in perturbed_r:
            return np.array([0.0, 0.1, 0.1])
        return np.zeros(3)

    center_mass = np.mean(list(positions.values()), axis=0)
    I3 = np.eye(3)
    JP_raw = np.zeros((3, 3))
    for pos in positions.values():
        dx = pos - center_mass
        JP_raw += node_mass * (np.dot(dx, dx) * I3 - np.outer(dx, dx))
    eigvals, V = np.linalg.eigh(JP_raw)
    xP = {n: V.T @ (p - center_mass) for n, p in positions.items()}

    total_m = node_mass * grid * grid * 2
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

    # Add nodes layer C first (MATLAB order: loops over i,j producing C then R)
    for i in range(1, grid + 1):
        for j in range(1, grid + 1):
            for layer, names_dict in [('C', c_names), ('R', r_names)]:
                name = names_dict[(i, j)]
                C1.add_node(FlexNode(
                    name=name, m=node_mass, mu=node_mass,
                    xP=xP[name].copy(),
                    neighbors=neighbors(i, j, layer),
                    fixed=(name in fixed),
                    deltaP=init_delta(name),
                    omegaP=np.zeros(3), deltaP_d=np.zeros(3), omegaP_d=np.zeros(3),
                ))

    sys_.add_body(C1)
    sys_.add_joint(FixJoint(name='Fix', body_1='C1'))
    return sys_


def main():
    print("Building 4×4×2 elastic block …")
    system = build_system()

    print("Integrating (t=0..5 s, dt=0.05) …")
    result = system.run(t_span=(0.0, 5.0), dt=0.05, rtol=1e-5, atol=1e-8)

    t = result['t']
    C1r = result['C1']
    b   = system.bodies['C1']
    free_nodes = [n for n, nd in b.nodes.items() if not nd.fixed]

    # Corner node trajectory
    corner = 'C4x4'
    plt.figure()
    plt.plot(t, C1r[corner][:, 1], label='y')
    plt.plot(t, C1r[corner][:, 2], label='z')
    plt.xlabel('t [s]'); plt.ylabel('[m]')
    plt.title(f'Elastic block — {corner} y/z positions')
    plt.legend()

    # YZ scatter: all nodes at final time
    plt.figure()
    for name in free_nodes:
        pos = C1r[name]
        plt.plot(pos[-1, 1], pos[-1, 2], 'b.', markersize=4)
    plt.xlabel('y'); plt.ylabel('z')
    plt.title('Elastic block — node positions at t_final (YZ)')

    plot_constraint_error(result, title='Elastic block — Constraint error')

    print(f"Done.  Free nodes: {len(free_nodes)}")
    print(f"  {corner}: {C1r[corner][-1]}")
    print(f"  Constraint error max: {result['err'].max():.2e}")
    plt.show()


if __name__ == '__main__':
    main()
