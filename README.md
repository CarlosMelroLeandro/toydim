# ToyDIM — Multibody Dynamics Library

ToyDIM is an open-source Python library for simulating rigid and flexible multibody systems.
It implements the **Augmented Lagrange Formulation** with **Euler parameters** (unit quaternions) for rotation, integrates via `scipy.integrate.solve_ivp`, and includes Baumgarte constraint stabilisation.

Unlike commercial packages that hide their formulations behind graphical interfaces, ToyDIM exposes every step of the equation-of-motion pipeline as readable, modifiable Python code.
It is designed to be used **alongside a textbook**, not instead of one.

---

## Who is this for?

ToyDIM targets **graduate and advanced undergraduate students** of computational mechanics, mechanical engineering, and aerospace engineering who want to:

- understand *why* constrained dynamics simulations work, not just how to run them;
- read and modify the mass-matrix assembly, constraint Jacobian, and linear solve in full;
- validate their textbook exercises against a working numerical implementation;
- compare a Python implementation with the companion MATLAB source (`matlab/`).

---

## Documentation

| Document | What it covers |
|----------|---------------|
| **[MANUAL.md](MANUAL.md)** | Complete API reference with worked examples for every feature |
| **[paper/toydim_paper.md](paper/toydim_paper.md)** | Academic paper describing the library and its pedagogical design |
| `toydim/examples/` | Five runnable scripts of increasing complexity |

---

## Installation

```bash
git clone https://github.com/CarlosMelroLeandro/toydim
cd toydim
pip install -e .
```

Requires Python ≥ 3.9 · `numpy` · `scipy` · `matplotlib`

---

## Learning path

The five included examples form a deliberate progression — each step adds one new concept while reusing everything learned before:

| Step | Example | New concept |
|------|---------|-------------|
| 1 | `rods_spherical` | Bodies, points, spherical joints, constraint error |
| 2 | `rods_revolute` | Revolute joints, rotation axis, gimbal-lock avoidance |
| 3 | `slider_crank` | Kinematic chains, RevoluteJoint2, motors (actuation) |
| 4 | `elastic_rod_16` | Flexible bodies, FE nodes, stiffness matrix assembly |
| 5 | `elastic_surface` / `elastic_block` | 2-D and 3-D flexible meshes |

Run any example with:

```bash
python -m toydim.examples.rods_spherical
python -m toydim.examples.slider_crank
python -m toydim.examples.elastic_rod_16
```

---

## Minimal working example

A single-rod spherical pendulum in 15 lines:

```python
import numpy as np
from toydim import MultibodySystem, RigidBody, BodyGeometry, FixJoint, SphericalJoint

sys_ = MultibodySystem()
sys_.set_gravity([0., 0., -9.81])

ground = RigidBody('Ground', BodyGeometry(1., np.eye(3)),
                   np.zeros(3), np.array([1.,0.,0.,0.]), np.zeros(3), np.zeros(3))
ground.add_point('P1', np.zeros(3))

rod = RigidBody('Rod', BodyGeometry(1., np.diag([1/12, .5, 1/12])),
                np.array([0., 0.5, 0.]), np.array([1.,0.,0.,0.]), np.zeros(3), np.zeros(3))
rod.add_point('P1', np.array([0., -0.5, 0.]))

sys_.add_body(ground); sys_.add_body(rod)
sys_.add_joint(FixJoint('Fix', body_1='Ground'))
sys_.add_joint(SphericalJoint('J1', body_1='Ground', body_2='Rod', point='P1'))

result = sys_.run(t_span=(0., 5.), dt=0.01)
print("Max constraint error:", result['err'].max())   # < 1e-4 with default Baumgarte
```

See [MANUAL.md](MANUAL.md) for the complete API, all joint types, flexible bodies, contact, and visualisation.

---

## Formulation

The equations of motion are assembled at each integration step as the saddle-point system:

$$\begin{bmatrix} M & D^T \\ D & 0 \end{bmatrix} \begin{bmatrix} \ddot{q} \\ \lambda \end{bmatrix} = \begin{bmatrix} f \\ \gamma - 2\alpha\dot{\Phi} - \beta^2\Phi \end{bmatrix}$$

**M** — global mass matrix · **D** — constraint Jacobian · **λ** — Lagrange multipliers  
**Φ** — constraint violation · α = β = 5 (Baumgarte stabilisation, default)

Rotation uses Euler parameters (unit quaternions), avoiding gimbal lock. The complete derivation and implementation discussion are in the [paper](paper/toydim_paper.md).

---

## Repository structure

```
toydim/          Python library
├── body.py      RigidBody, BodyGeometry, FlexNode, Motor
├── joint.py     FixJoint, SphericalJoint, RevoluteJoint, RevoluteJoint2, ...
├── system.py    MultibodySystem — EOM assembly + RK45 integration
├── math_utils.py Euler parameter utilities (rotation_matrix, skew, ...)
├── contact.py   Voxel-grid contact + Hunt–Crossley force model
├── visualization.py plot helpers + 3-D animation
└── examples/    five runnable example scripts

matlab/          Original MATLAB implementation (ToyDIMtools)
notebooks/       Jupyter notebooks
paper/           Academic paper (toydim_paper.md)
MANUAL.md        Full API reference and worked examples
```

---

## Recommended reading

The library implements the formulations described in:

- A. A. Shabana, *Dynamics of Multibody Systems*, 5th ed., Cambridge University Press, 2020.
- J. García de Jalón and E. Bayo, *Kinematic and Dynamic Simulation of Multibody Systems*, Springer, 1994.
- P. E. Nikravesh, *Computer-Aided Analysis of Mechanical Systems*, Prentice-Hall, 1988.
- J. Baumgarte, "Stabilization of constraints and integrals of motion in dynamical systems," *Comput. Methods Appl. Mech. Eng.*, 1972.

---

## Citing ToyDIM

If you use ToyDIM in teaching or research, please cite the accompanying paper:

> Leandro, C.M. (2026). *ToyDIM: A Python Library for Teaching Rigid and Flexible Multibody Dynamics.* https://github.com/CarlosMelroLeandro/toydim

---

## Licence

MIT
