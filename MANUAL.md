# ToyDIM — User Manual

**ToyDIM** is a Python library for rigid and flexible multibody dynamics.  
It implements the **Augmented Lagrange Formulation** with **Euler parameters** (unit quaternions) for rotation, uses `scipy.integrate.solve_ivp` (RK45) for time integration, and includes Baumgarte constraint stabilisation.

---

## Table of Contents

1. [Installation](#1-installation)
2. [Core concepts](#2-core-concepts)
3. [Rigid bodies](#3-rigid-bodies)
4. [Points and vectors](#4-points-and-vectors)
5. [Joints](#5-joints)
6. [Motors (actuators)](#6-motors-actuators)
7. [Running a simulation](#7-running-a-simulation)
8. [Reading results](#8-reading-results)
9. [Visualization](#9-visualization)
10. [Flexible bodies](#10-flexible-bodies)
11. [Elastic-network springs](#11-elastic-network-springs)
12. [Contact detection](#12-contact-detection)
13. [Solver options](#13-solver-options)
14. [Complete examples](#14-complete-examples)

---

## 1. Installation

```bash
pip install -e .
```

**Requirements:** Python ≥ 3.9, `numpy ≥ 1.24`, `scipy ≥ 1.10`, `matplotlib ≥ 3.6`.

All public symbols are available directly from the package root:

```python
from toydim import (
    MultibodySystem, WorldConfig,
    RigidBody, BodyGeometry, Point, BodyVector, FlexNode, Motor,
    FixJoint, FixSlideJoint, SphericalJoint,
    RevoluteJoint, RevoluteJoint2,
    PrismaticJoint, NormalV0Joint, make_joint,
    rotation_matrix, euler_global, euler_local,
    skew, projector, plane_dist,
)
```

---

## 2. Core concepts

### 2.1 Equations of motion

The library assembles and solves the following saddle-point system at each ODE step:

$$\begin{bmatrix} M & D^T \\ D & 0 \end{bmatrix} \begin{bmatrix} \ddot{q} \\ \lambda \end{bmatrix} = \begin{bmatrix} f \\ \gamma - 2\alpha\dot{\Phi} - \beta^2\Phi \end{bmatrix}$$

| Symbol | Meaning |
|--------|---------|
| **M** | Global mass matrix |
| **D** | Constraint Jacobian |
| **λ** | Lagrange multipliers (reaction forces) |
| **f** | Generalised force vector |
| **Φ** | Constraint violation vector |
| **γ** | Quadratic-velocity term |
| α, β | Baumgarte stabilisation parameters (default 5) |

### 2.2 Rotation representation

Rotation is encoded as a unit quaternion (Euler parameters):

```
p = [e0, e1, e2, e3]    with  e0² + e1² + e2² + e3² = 1
```

`e0` is the scalar part; `[e1, e2, e3]` is the vector part.  
The identity rotation is `[1, 0, 0, 0]`.  
The rotation matrix **A** (body → global) is computed via `rotation_matrix(p)`.

### 2.3 Body state vector

Each rigid body contributes **13 scalar states**:

```
[r(3), p(4), r_d(3), wP(3)]
```

| Variable | Description |
|----------|-------------|
| `r` | Centre-of-mass position in global frame (m) |
| `p` | Euler parameters (unit quaternion) |
| `r_d` | Linear velocity in global frame (m/s) |
| `wP` | Angular velocity in body **principal** frame (rad/s) |

---

## 3. Rigid bodies

### 3.1 BodyGeometry

Stores inertial properties:

```python
from toydim import BodyGeometry
import numpy as np

geo = BodyGeometry(
    m=2.5,                              # total mass [kg]
    JP=np.diag([0.1, 0.4, 0.4]),       # inertia tensor in body principal frame [kg·m²]
)
```

`JP` must be expressed in the body's **principal frame** — i.e. it should be diagonal (or close to diagonal) with the principal axes aligned to the body's local axes.

**Common inertia tensors:**

```python
# Uniform rod, length h, radius r, axis along local-y:
def rod_JP(m, h, r):
    Ixx = m * (3*r**2 + h**2) / 12.0
    Iyy = m * r**2 / 2.0
    return np.diag([Ixx, Iyy, Ixx])

# Solid sphere of radius r:
def sphere_JP(m, r):
    I = 2.0/5.0 * m * r**2
    return np.diag([I, I, I])

# Rectangular box, sides a×b×c:
def box_JP(m, a, b, c):
    return np.diag([
        m*(b**2 + c**2)/12,
        m*(a**2 + c**2)/12,
        m*(a**2 + b**2)/12,
    ])
```

### 3.2 RigidBody

```python
from toydim import RigidBody, BodyGeometry
import numpy as np

body = RigidBody(
    name='Rod1',
    geo=BodyGeometry(m=1.0, JP=rod_JP(1.0, 1.0, 0.05)),
    r=np.array([0.0, 1.0, 0.0]),            # initial CoM position
    p=np.array([1.0, 0.0, 0.0, 0.0]),       # identity rotation
    r_d=np.zeros(3),                          # initial linear velocity
    wP=np.zeros(3),                           # initial angular velocity (body frame)
)
```

**Factory method for cylindrical rods** (axis along local-y):

```python
rod = RigidBody.rod(
    name='Rod1',
    m=1.0, h=1.0, r=0.05,               # mass, length, radius
    r0=np.array([0.0, 0.5, 0.0]),        # initial CoM position
    p0=np.array([1.0, 0.0, 0.0, 0.0]),  # initial orientation
)
```

### 3.3 The Ground body

Most systems need a fixed reference body. By convention this is called `'Ground'`; any non-zero mass and identity inertia work since it is constrained by a `FixJoint`:

```python
ground = RigidBody(
    name='Ground',
    geo=BodyGeometry(m=1.0, JP=np.eye(3)),
    r=np.zeros(3),
    p=np.array([1.0, 0.0, 0.0, 0.0]),
    r_d=np.zeros(3), wP=np.zeros(3),
)
```

---

## 4. Points and vectors

Before adding joints you must attach **named points** (positions) and **named vectors** (directions) to the relevant bodies. Both are defined in the body's **local principal frame**.

### 4.1 Points

A point marks a location on the body — used as a joint anchor:

```python
body.add_point('P1', np.array([0.0, -0.5, 0.0]))   # local position
body.add_point('P2', np.array([0.0,  0.5, 0.0]))
```

At each time step the library computes:
- `pt.sP` — global offset from CoM: `A @ sPp`
- `pt.rP` — global position: `r + sP`
- `pt.rP_d` — global velocity

### 4.2 Vectors

A vector marks a direction on the body — used as a revolute axis:

```python
body.add_vector('V1', np.array([1.0, 0.0, 0.0]))   # local direction
```

At each step the library computes the rotated direction `vec.s = A @ sP`.

---

## 5. Joints

Every joint removes a number of degrees of freedom by enforcing algebraic constraints. The library assembles all joint Jacobians into the global **D** matrix.

### 5.1 FixJoint — 6 constraints (body fixed in space)

Pins a body to the inertial frame. Required for every "ground" body:

```python
from toydim import FixJoint

sys_.add_joint(FixJoint(name='Fix', body_1='Ground'))
```

### 5.2 FixSlideJoint — 5 constraints (translation along local-z allowed)

Fixes orientation and two translations; allows sliding along the body's local z-axis:

```python
from toydim import FixSlideJoint

sys_.add_joint(FixSlideJoint(name='Slide', body_1='C3'))
```

### 5.3 SphericalJoint — 3 constraints (ball-and-socket)

Enforces point coincidence between two bodies. Both bodies must have a point with the **same name**:

```python
from toydim import SphericalJoint

# body_1 and body_2 must both have point 'P1'
sys_.add_joint(SphericalJoint(
    name='J1',
    body_1='Ground',
    body_2='Rod1',
    point='P1',
))
```

### 5.4 RevoluteJoint — 6 constraint rows (hinge, cross-product formulation)

Shares a point and aligns a vector (axis) in both bodies. Uses `cross(v_i, v_j) = 0`, which produces 3 rows (rank 2 — the system relies on regularisation to handle the rank deficiency):

```python
from toydim import RevoluteJoint

# body_1 has point 'P1' and vector 'V1'; body_2 also has point 'P1' and vector 'V1'
sys_.add_joint(RevoluteJoint(
    name='J1',
    body_1='Ground',
    body_2='Rod1',
    point='P1',
    vector='V1',
))
```

### 5.5 RevoluteJoint2 — 5 constraints (hinge, dot-product formulation)

Alternative revolute that uses two dot-product constraints instead of the cross product, giving exactly 5 independent equations. Requires one axis vector in `body_1` and two perpendicular vectors in `body_2`:

```python
from toydim import RevoluteJoint2

# Ground has V0=[1,0,0], V1=[0,1,0], V2=[0,0,1]
# Rod1 also has V0, V1, V2
sys_.add_joint(RevoluteJoint2(
    name='J1',
    body_1='Ground',
    body_2='Rod1',
    point='P1',
    vector1='V0',    # axis in body_1
    vector11='V1',   # perpendicular in body_2
    vector12='V2',   # another perpendicular in body_2
))
```

### 5.6 PrismaticJoint — 4 constraints (sliding, orientation only)

Allows translation along a shared axis; fixes all rotational DOFs. No point coincidence is enforced — only orientation:

```python
from toydim import PrismaticJoint

# Slide axis along s1 in body_1; s2, s3 are perpendicular in body_2
sys_.add_joint(PrismaticJoint(
    name='Prism1',
    body_1='Rail',
    body_2='Slider',
    s1='Vaxis',
    s2='Vperp1',
    s3='Vperp2',
))
```

### 5.7 NormalV0Joint — 2 constraints + potential gradient force

Two orientation constraints identical to the orientation part of `RevoluteJoint2`, plus an external body force computed from a user-supplied gradient function. Useful for potential-driven constraints:

```python
from toydim import NormalV0Joint

sys_.add_joint(NormalV0Joint(
    name='NV',
    body_1='A', body_2='B',
    point='P1',
    vector1='V1', vector11='V11', vector12='V12',
    potential_grad=lambda rA, rB: (rB - rA) * 100.0,  # spring-like
))
```

### 5.8 make_joint — factory from MATLAB type strings

Creates any joint type using the MATLAB-compatible type string:

```python
from toydim import make_joint

j = make_joint('J1', 'She',  body_1='A', body_2='B', point='P1')
j = make_joint('J2', 'Rev',  body_1='A', body_2='B', point='P1', vector='V1')
j = make_joint('J3', 'Fix',  body_1='Ground')
```

| Type string | Joint class |
|-------------|-------------|
| `'Fix'` | `FixJoint` |
| `'FixSlide'` | `FixSlideJoint` |
| `'She'` | `SphericalJoint` |
| `'Rev'` | `RevoluteJoint` |
| `'Rev2'` | `RevoluteJoint2` |
| `'Prism'` | `PrismaticJoint` |
| `'NormalV0'` | `NormalV0Joint` |

### 5.9 Joint constraint counts

| Joint | Constraints removed | DOF remaining (6 − n) |
|-------|--------------------|-----------------------|
| `FixJoint` | 6 | 0 |
| `FixSlideJoint` | 5 | 1 (z-translation) |
| `SphericalJoint` | 3 | 3 (all rotations) |
| `RevoluteJoint` | 6 rows (rank 5) | 1 (rotation about axis) |
| `RevoluteJoint2` | 5 | 1 (rotation about axis) |
| `PrismaticJoint` | 4 | 2 (translation + rotation about axis) |
| `NormalV0Joint` | 2 | 4 |

---

## 6. Motors (actuators)

A `Motor` applies a constant force vector at a named point on a body. The force is expressed in the body's **local frame**:

```python
from toydim import Motor

motor = Motor(
    name='Drive',
    body='Crank',
    point='P2',
    force=np.array([0.0, 0.0, 0.001]),   # local-frame force [N]
)
sys_.add_motor(motor)
```

The applied global force at each step is: `b.f += A @ (sPp + force)` — matching the MATLAB convention from `Slieder_Crank_v01.m`.

---

## 7. Running a simulation

### 7.1 Building a system

```python
from toydim import MultibodySystem

sys_ = MultibodySystem()
sys_.set_gravity([0.0, 0.0, -9.81])   # global gravity vector [m/s²]

sys_.add_body(ground)
sys_.add_body(rod)
sys_.add_joint(FixJoint('Fix', body_1='Ground'))
sys_.add_joint(SphericalJoint('J1', body_1='Ground', body_2='rod', point='P1'))
```

Bodies and joints are stored in insertion order, which determines the block layout of **M** and **D**.

### 7.2 Integration

```python
result = sys_.run(
    t_span=(0.0, 10.0),   # start and end time [s]
    dt=0.01,               # output time step [s]
    rtol=1e-5,             # relative tolerance for RK45
    atol=1e-8,             # absolute tolerance for RK45
    method='RK45',         # scipy integrator ('RK45', 'DOP853', 'Radau', ...)
)
```

`dt` controls the density of **output** points via `t_eval`; the adaptive step-size integrator may take much smaller internal steps to meet tolerance.

**Stiff systems** (high stiffness, many constraints): try `method='Radau'` or `method='BDF'` with tighter tolerances.

---

## 8. Reading results

`run()` returns a plain Python `dict`:

```python
t   = result['t']           # time array  shape (N,)
err = result['err']         # constraint violation ‖Φ‖ per ODE step, shape (~steps,)

# Per-body data — accessed by body name:
r   = result['Rod1']['r']   # CoM positions,  shape (N, 3)
vel = result['Rod1']['vel'] # CoM velocities, shape (N, 3)

# Named points (if body has point 'P2'):
p2  = result['Rod1']['P2']  # global position of P2, shape (N, 3)

# Flexible node global positions (if body is flexible and has node 'C108C'):
n8  = result['C1']['C108C'] # shape (N, 3)
```

### 8.1 Extracting coordinates

```python
# x, y, z components of CoM trajectory:
x = result['Rod1']['r'][:, 0]
y = result['Rod1']['r'][:, 1]
z = result['Rod1']['r'][:, 2]

# Speed over time:
import numpy as np
speed = np.linalg.norm(result['Rod1']['vel'], axis=1)

# Displacement of point P2 along z:
p2_z = result['Rod1']['P2'][:, 2]
```

### 8.2 Constraint error

The `err` array has one entry per ODE evaluation (not per output point), so its length is typically much larger than `len(result['t'])`. A healthy simulation keeps the error below ~10⁻⁶:

```python
print(f"Max constraint error: {result['err'].max():.2e}")
```

---

## 9. Visualization

All plot helpers accept the `result` dict from `run()`.

### 9.1 CoM trajectories (2-D projections)

```python
from toydim import visualization

visualization.plot_trajectories(
    result,
    body_names=['Ground', 'C1', 'C2'],
    projections=[('y', 'z'), ('x', 'y')],   # default: all three planes
    title='My system — trajectories',
)
```

### 9.2 Speed over time

```python
visualization.plot_velocities(
    result,
    body_names=['C1', 'C2'],
    title='Speed |v(t)|',
)
```

### 9.3 Constraint error

```python
visualization.plot_constraint_error(
    result,
    title='Constraint violation',
)
```

### 9.4 3-D animation

```python
anim = visualization.animate_3d(
    result,
    body_names=['C1', 'C2', 'C3'],
    point_names={'C1': ['P1', 'P2']},   # optional extra point spheres
    sphere_radius=0.08,
    fps=30,
    save_path='sim.mp4',                 # optional; requires ffmpeg
)
import matplotlib.pyplot as plt
plt.show()
```

---

## 10. Flexible bodies

A flexible body is a `RigidBody` with `flexible=True` and a set of `FlexNode` objects. Each free node adds 12 scalar states to the ODE vector.

### 10.1 FlexNode

```python
from toydim import FlexNode

node = FlexNode(
    name='N1',
    m=0.5,                                    # nodal mass [kg]
    mu=0.05,                                  # nodal rotational inertia [kg·m²]
    xP=np.array([0.0, 0.0, 1.0]),            # equilibrium position in body principal frame
    neighbors=['N0', 'N2'],                   # names of spring-connected neighbours
    fixed=False,                               # True → pinned, excluded from ODE
    deltaP=np.zeros(3),                        # initial displacement from equilibrium
    omegaP=np.zeros(3),                       # initial angular displacement
    deltaP_d=np.zeros(3),                     # initial linear velocity
    omegaP_d=np.zeros(3),                    # initial angular velocity
)
```

**State variables per free node (12 scalars):**

| Variable | Description |
|----------|-------------|
| `deltaP` | Displacement from equilibrium in body principal frame |
| `omegaP` | Angular displacement in body principal frame |
| `deltaP_d` | Linear velocity (body frame) |
| `omegaP_d` | Angular velocity (body frame) |

### 10.2 Building a flexible body

The key steps are:

1. Define node positions in global space and compute the **body principal frame** via eigendecomposition of the inertia tensor.
2. Transform all node positions to the principal frame (`xP = V.T @ (pos - center_mass)`).
3. Set `flexible=True` and provide `stiffness` (spring constant between neighbours).
4. Add a `FixJoint` or `SphericalJoint` to anchor the body's reference frame.

```python
from toydim import RigidBody, BodyGeometry, FlexNode, FixJoint, MultibodySystem
import numpy as np

# --- Node layout (3 nodes in a chain along z) ---
positions = {
    'N0': np.array([0.0, 0.0, 0.0]),
    'N1': np.array([0.0, 0.0, 1.0]),
    'N2': np.array([0.0, 0.0, 2.0]),
}
neighbors = {
    'N0': ['N1'],
    'N1': ['N0', 'N2'],
    'N2': ['N1'],
}
fixed_nodes = {'N0'}   # pin one end

# --- Compute body principal frame ---
center = np.mean(list(positions.values()), axis=0)
JP_raw = np.zeros((3, 3))
for pos in positions.values():
    dx = pos - center
    JP_raw += np.dot(dx, dx) * np.eye(3) - np.outer(dx, dx)
eigvals, V = np.linalg.eigh(JP_raw)
xP = {name: V.T @ (pos - center) for name, pos in positions.items()}

# --- Build body ---
body = RigidBody(
    name='C1',
    geo=BodyGeometry(m=3.0, JP=np.diag(eigvals)),
    r=center.copy(),
    p=np.array([1.0, 0.0, 0.0, 0.0]),
    r_d=np.zeros(3), wP=np.zeros(3),
    flexible=True,
    stiffness=10000.0,          # spring constant [N/m]
)
body.add_point('P1', np.zeros(3))

for name in ['N0', 'N1', 'N2']:
    body.add_node(FlexNode(
        name=name, m=1.0, mu=0.1,
        xP=xP[name].copy(),
        neighbors=neighbors[name],
        fixed=(name in fixed_nodes),
        deltaP=np.zeros(3),
        omegaP=np.zeros(3),
        deltaP_d=np.zeros(3),
        omegaP_d=np.zeros(3),
    ))

sys_ = MultibodySystem()
sys_.set_gravity([0.0, 0.0, 0.0])
sys_.add_body(body)
sys_.add_joint(FixJoint(name='Fix', body_1='C1'))

result = sys_.run(t_span=(0.0, 5.0), dt=0.05)
```

### 10.3 Accessing node results

Node global positions are stored in `result[body_name][node_name]`:

```python
n1_pos = result['C1']['N1']   # shape (N, 3)
n1_z   = n1_pos[:, 2]         # z-coordinate over time
```

### 10.4 Important notes

- **Fixed nodes** (`fixed=True`) are pinned at `r + A @ xP` and do not appear in the ODE state. You need at least one fixed node to prevent rigid-body drift (unless you add a `FixJoint`).
- The body's `stiffness` value is a single scalar applied uniformly to all spring connections. The spring force between two nodes uses a rank-1 (axial) formulation: `F_ij = k * outer(dr, dr) / |dr|²`.
- `mu` (rotational inertia per node) should be non-zero to avoid a singular mass matrix for the rotational DOF of nodes.

---

## 11. Elastic-network springs

A simpler alternative to flexible bodies: multiple rigid bodies connected by body-to-body springs. Enable with `world.elastic_net = True`.

Each body stores its spring connections:

```python
body = RigidBody(
    name='C2',
    geo=BodyGeometry(m=1.0, JP=np.eye(3)),
    r=np.array([0.0, 2.0, 0.0]),
    p=np.array([1.0, 0.0, 0.0, 0.0]),
    r_d=np.zeros(3), wP=np.zeros(3),
    net_neighbors=['C1', 'C3'],    # body names to spring-connect to
    net_stiffness=[100.0, 10.0],   # spring constants [N/m]
    net_lengths=[1.0, 1.0],        # rest lengths squared (L₀²) [m²]
)
```

Activate the network on the system:

```python
sys_.world.elastic_net = True
sys_.world.potential = lambda d, k: k / 2.0 * d   # default; d = |r_AB|² - L₀²
```

The default potential computes force magnitude as `F = k/2 * (|d|² − L₀²) * d/|d|`.  
You can supply any custom function `f(squared_distance_deviation, stiffness) → scalar`.

> **Note:** When `elastic_net` is active, the body's gravitational acceleration `b.f` is overridden by the spring force for bodies that have `net_neighbors`. Set `sys_.set_gravity([0, 0, 0])` or account for gravity separately.

---

## 12. Contact detection

ToyDIM implements a voxel-grid broad phase with Hunt-Crossley contact mechanics. Each contactable body needs a shape function and a normal function.

### 12.1 Setup

```python
sys_.setup_contact(
    delta=0.1,                          # voxel edge length [m]
    world_box=[[-5,-5,-5],[5,5,5]],     # bounding box [[min],[max]]
    K=2e4,                              # Hunt-Crossley stiffness
    tol=1e-3,                           # bisection tolerance [m]
    debug=False,
)
```

### 12.2 Per-body contact geometry

```python
# Sphere of radius R:
R = 0.5
body.setup_contact(
    shape_fn  = lambda rP_local: float(rP_local @ rP_local) <= R**2,
    normal_fn = lambda rP_local: rP_local / np.linalg.norm(rP_local),
    box_local = np.array([[-R,-R,-R],[R,R,R]]),
    ord=0,    # unique bit index per body (0,1,2,...)
)
```

`rP_local` is the candidate point in the body's **local frame** (`A.T @ (r_global − r_body)`).

- `shape_fn(rP_local) → bool` — returns `True` if the point is inside the body.
- `normal_fn(rP_local) → np.ndarray` — returns the outward surface normal at that local point.
- `box_local` — axis-aligned bounding box in local frame used for voxel sweep.
- `ord` — each body that participates in contact must have a unique integer in `[0, 62]`.

### 12.3 Contact force model

The Hunt-Crossley force is:

```
F = K * δ^(3/2)
```

where δ is the penetration depth found by bisection. The force is applied in the direction of `normal_fn` evaluated at the contact point.

---

## 13. Solver options

### 13.1 WorldConfig

`sys_.world` is a `WorldConfig` dataclass with the following fields:

| Field | Default | Description |
|-------|---------|-------------|
| `gravity` | `[0,0,0]` | Global gravitational acceleration (set via `set_gravity`) |
| `alpha` | `5.0` | Baumgarte velocity stabilisation coefficient |
| `beta` | `5.0` | Baumgarte position stabilisation coefficient |
| `regularisation` | `True` | Use Tikhonov regularisation for the linear solve |
| `R_factor` | `1e-15` | Tikhonov regularisation parameter |
| `elastic_net` | `False` | Enable body-to-body spring network |
| `flexible` | `False` | Set automatically when any body has `flexible=True` |
| `FMN_contact` | `False` | Enable voxel contact (set via `setup_contact`) |
| `potential` | `None` | Custom spring potential for elastic-net mode |

### 13.2 Baumgarte stabilisation

The Baumgarte terms `−2α Φ̇ − β² Φ` in the constraint RHS damp constraint violations:

- `alpha` controls velocity-level damping (how fast velocity violations decay).
- `beta` controls position-level damping (how fast position violations decay).

Default `alpha = beta = 5` works well for most problems. Increase to 10–20 for stiffer constraint satisfaction; decrease if oscillations appear.

### 13.3 Regularisation

Tikhonov regularisation solves `(ZᵀZ + ε·I) x = Zᵀ f` instead of `Zx = f`, improving numerical stability when **D** has near-zero rows (e.g. from the rank-2 cross-product revolute). The default `R_factor = 1e-15` is suitable for double precision. Set `regularisation = False` to use a direct solve.

### 13.4 Integration tolerances

```python
result = sys_.run(
    t_span=(0.0, 10.0),
    dt=0.01,
    rtol=1e-5,   # relative tolerance (default)
    atol=1e-8,   # absolute tolerance (default)
    method='RK45',
)
```

Tighter tolerances → smaller integration steps → more accurate but slower. For flexible bodies or stiff springs, try `rtol=1e-8, atol=1e-10` or switch to `method='Radau'`.

---

## 14. Complete examples

### 14.1 Simple pendulum (spherical joint)

```python
import numpy as np
from toydim import (MultibodySystem, RigidBody, BodyGeometry,
                    FixJoint, SphericalJoint)
from toydim import visualization

sys_ = MultibodySystem()
sys_.set_gravity([0.0, 0.0, -9.81])

# Ground
ground = RigidBody(
    name='Ground',
    geo=BodyGeometry(m=1.0, JP=np.eye(3)),
    r=np.zeros(3), p=np.array([1.,0.,0.,0.]),
    r_d=np.zeros(3), wP=np.zeros(3),
)
ground.add_point('P1', np.array([0., 0., 0.]))

# Rod (pendulum), length 1 m, axis along y
rod_geo = BodyGeometry(
    m=1.0,
    JP=np.diag([1/12, 0.5, 1/12]),   # thin rod along y
)
rod = RigidBody(
    name='Rod',
    geo=rod_geo,
    r=np.array([0., 0.5, 0.]),        # CoM at y=0.5
    p=np.array([1.,0.,0.,0.]),
    r_d=np.zeros(3), wP=np.zeros(3),
)
rod.add_point('P1', np.array([0., -0.5, 0.]))   # top end

sys_.add_body(ground)
sys_.add_body(rod)
sys_.add_joint(FixJoint('Fix', body_1='Ground'))
sys_.add_joint(SphericalJoint('J1', body_1='Ground', body_2='Rod', point='P1'))

result = sys_.run(t_span=(0., 5.), dt=0.01)

# Print final position
print("Final CoM:", result['Rod']['r'][-1])
print("Max constraint error:", result['err'].max())

visualization.plot_trajectories(result, ['Rod'], title='Pendulum')
```

---

### 14.2 Three-rod chain with spherical joints

```python
import numpy as np
from toydim import (MultibodySystem, RigidBody, BodyGeometry,
                    FixJoint, SphericalJoint)

def rod_JP(m, h, r):
    return np.diag([m*(3*r**2+h**2)/12, m*r**2/2, m*(3*r**2+h**2)/12])

sys_ = MultibodySystem()
sys_.set_gravity([0., 0., -0.00981])

ground = RigidBody('Ground', BodyGeometry(1., np.eye(3)),
                   np.zeros(3), np.array([1.,0.,0.,0.]), np.zeros(3), np.zeros(3))
ground.add_point('P1', np.array([0., 0.5, 0.]))

rods = []
for i in range(1, 4):
    b = RigidBody(f'C{i}', BodyGeometry(1., rod_JP(1.,1.,1.)),
                  np.array([0., float(i), 0.]), np.array([1.,0.,0.,0.]),
                  np.zeros(3), np.zeros(3))
    b.add_point('P1', np.array([0., -0.5, 0.]))
    b.add_point('P2', np.array([0.,  0.5, 0.]))
    rods.append(b)

sys_.add_body(ground)
for b in rods:
    sys_.add_body(b)

sys_.add_joint(FixJoint('Fix', 'Ground'))
sys_.add_joint(SphericalJoint('J1', 'Ground', 'C1', 'P1'))
sys_.add_joint(SphericalJoint('J2', 'C1',     'C2', 'P2'))
# Note: C1's P2 and C2's P1 must coincide — rename to share the same name:
# (In the real example both bodies use 'P2' and 'P3' respectively — see examples/rods_spherical.py)

result = sys_.run(t_span=(0., 10.), dt=0.01)
```

See `toydim/examples/rods_spherical.py` for the complete working version.

---

### 14.3 Slider-crank mechanism with motor

```python
import numpy as np
from toydim import (MultibodySystem, RigidBody, BodyGeometry, Motor,
                    FixJoint, RevoluteJoint2, FixSlideJoint)

def rod_JP(m, h, r):
    return np.diag([m*(3*r**2+h**2)/12, m*r**2/2, m*(3*r**2+h**2)/12])

sys_ = MultibodySystem()
sys_.set_gravity([0., 0., 0.])

# Ground with standard axis vectors
ground = RigidBody('Ground', BodyGeometry(1., np.eye(3)),
                   np.zeros(3), np.array([1.,0.,0.,0.]), np.zeros(3), np.zeros(3))
ground.add_point('P1', np.array([0., 0.5, 0.]))
ground.add_vector('V0', np.array([1.,0.,0.]))
ground.add_vector('V1', np.array([0.,1.,0.]))
ground.add_vector('V2', np.array([0.,0.,1.]))

# Crank, connecting rod, and slider — see examples/slider_crank.py for full ICs
# (initial conditions must satisfy the constraints)

# Motor drives the crank at point P2
sys_.add_motor(Motor('Drive', body='C1', point='P2',
                     force=np.array([0., 0., 0.001])))

result = sys_.run(t_span=(0., 5.), dt=0.001)
```

Full system: `python -m toydim.examples.slider_crank`

---

### 14.4 Elastic rod (16-node chain)

```python
import numpy as np
from toydim import RigidBody, BodyGeometry, FlexNode, FixJoint, MultibodySystem

n = 16
stiffness = 10.0

node_names = [f'N{i}' for i in range(n)]
positions = {name: np.array([0., 0., float(i)]) for i, name in enumerate(node_names)}
fixed = {node_names[0], node_names[-1]}   # pin both ends

# Principal frame
center = np.mean(list(positions.values()), axis=0)
JP_raw = np.zeros((3,3))
for pos in positions.values():
    dx = pos - center
    JP_raw += np.dot(dx,dx)*np.eye(3) - np.outer(dx,dx)
eigvals, V = np.linalg.eigh(JP_raw)
xP = {name: V.T @ (pos - center) for name, pos in positions.items()}

body = RigidBody('C1', BodyGeometry(float(n), np.diag(eigvals)),
                 center, np.array([1.,0.,0.,0.]), np.zeros(3), np.zeros(3),
                 flexible=True, stiffness=stiffness)
body.add_point('P1', np.zeros(3))

for i, name in enumerate(node_names):
    neighbors = [node_names[j] for j in [i-1, i+1] if 0 <= j < n]
    body.add_node(FlexNode(
        name=name, m=1.0, mu=0.1,
        xP=xP[name].copy(), neighbors=neighbors,
        fixed=(name in fixed),
        deltaP=np.array([0.05,0.,0.]) if name == 'N8' else np.zeros(3),
        omegaP=np.zeros(3), deltaP_d=np.zeros(3), omegaP_d=np.zeros(3),
    ))

sys_ = MultibodySystem()
sys_.set_gravity([0.,0.,0.])
sys_.add_body(body)
sys_.add_joint(FixJoint('Fix', body_1='C1'))

result = sys_.run(t_span=(0., 5.), dt=0.05)
print("Node N8 x range:", result['C1']['N8'][:,0].min(), "→", result['C1']['N8'][:,0].max())
```

Full version: `python -m toydim.examples.elastic_rod_16`

---

### 14.5 Harmonic chain (elastic-network)

```python
import numpy as np
from toydim import RigidBody, BodyGeometry, FixJoint, MultibodySystem

sys_ = MultibodySystem()
sys_.set_gravity([0.,0.,0.])
sys_.world.elastic_net = True
sys_.world.potential = lambda d, k: k / 2.0 * d

bodies_data = {
    'C1': (np.array([0.,1.,0.]), ['C2'],       [100.], [1.]),
    'C2': (np.array([0.,2.,0.]), ['C1','C3'],  [100.,10.], [1.,1.]),
    'C3': (np.array([0.,3.,0.]), ['C2','C4'],  [10.,1.],   [1.,1.]),
    'C4': (np.array([0.,4.1,0.]),['C3','C5'],  [1.,0.1],   [1.,1.]),   # displaced
    'C5': (np.array([0.,5.,0.]), ['C4'],       [0.1],       [1.]),
}
for name, (pos, nei, stiff, lens) in bodies_data.items():
    sys_.add_body(RigidBody(name, BodyGeometry(1., np.eye(3)),
                            pos, np.array([1.,0.,0.,0.]), np.zeros(3), np.zeros(3),
                            net_neighbors=nei, net_stiffness=stiff, net_lengths=lens))

sys_.add_joint(FixJoint('Fix1', body_1='C1'))
sys_.add_joint(FixJoint('Fix2', body_1='C5'))

result = sys_.run(t_span=(0., 30.), dt=0.001)
```

Full version: `python -m toydim.examples.harmonic`

---

## API quick reference

### MultibodySystem

| Method | Description |
|--------|-------------|
| `set_gravity(g)` | Set global gravitational acceleration `[gx, gy, gz]` |
| `add_body(body)` | Register a `RigidBody` |
| `add_joint(joint)` | Register a `Joint` |
| `add_motor(motor)` | Register a `Motor` |
| `setup_contact(delta, world_box, K, tol, debug)` | Enable voxel contact |
| `run(t_span, dt, rtol, atol, method)` | Integrate and return result dict |

### RigidBody

| Method / attribute | Description |
|--------------------|-------------|
| `add_point(name, sPp)` | Attach a named point in local frame |
| `add_vector(name, sP)` | Attach a named direction vector in local frame |
| `add_node(node)` | Attach a `FlexNode` (flexible bodies only) |
| `setup_contact(shape_fn, normal_fn, box_local, ord)` | Enable contact for this body |
| `RigidBody.rod(name, m, h, r, r0, p0, ...)` | Static factory for cylindrical rods |

### math_utils

| Function | Description |
|----------|-------------|
| `rotation_matrix(p)` | 3×3 rotation matrix from Euler parameters |
| `euler_global(p)` | Global Euler matrix G (3×4) |
| `euler_local(p)` | Local Euler matrix L (3×4) |
| `skew(v)` | 3×3 skew-symmetric matrix of v |
| `projector(n)` | Projector onto plane normal to n |
| `plane_dist(r, n, point)` | Signed distance from point to plane |
