# ToyDIM: A Python Library for Teaching Rigid and Flexible Multibody Dynamics

**Leandro**  
*Independent researcher*  
Correspondence: carlos.leandro@solidreturn.dev

---

## Abstract

**ToyDIM** is an open-source Python library for multibody dynamics simulation that implements the Augmented Lagrange Formulation (ALF) with Euler parameters (unit quaternions) for rotation. Unlike commercial packages that conceal their numerical methods behind graphical interfaces, ToyDIM exposes the full equation-of-motion assembly pipeline as readable, modifiable Python code, making it uniquely suited as a learning instrument. The library supports rigid bodies with arbitrary joint topologies, finite-element flexible bodies with spring networks, body-to-body elastic connections, and voxel-grid contact detection with Hunt–Crossley force models. Integration is performed via `scipy.integrate.solve_ivp` with user-selectable methods (RK45, Radau, BDF). Five worked examples of increasing complexity — from a spherical pendulum to a 32-node elastic block — provide a structured curriculum for graduate students of computational mechanics.

**Keywords:** multibody dynamics, Augmented Lagrange Formulation, Euler parameters, flexible bodies, Python, engineering education, open-source software

---

## Resumo (Português)

**ToyDIM** é uma biblioteca Python de código aberto para simulação de dinâmica de sistemas multicorpo que implementa a Formulação de Lagrange Aumentada (FLA) com parâmetros de Euler (quaterniões unitários) para representar rotações. Ao contrário dos pacotes comerciais que ocultam os seus métodos numéricos por detrás de interfaces gráficas, o ToyDIM expõe a totalidade do processo de assemblagem das equações de movimento em código Python legível e modificável, tornando-o particularmente adequado como instrumento de aprendizagem. A biblioteca suporta corpos rígidos com topologias de juntas arbitrárias, corpos flexíveis baseados em elementos finitos com redes de molas, ligações elásticas entre corpos e detecção de contacto por grelha de voxels com modelos de força de Hunt–Crossley. A integração temporal é realizada através de `scipy.integrate.solve_ivp`. Cinco exemplos de complexidade crescente — desde um pêndulo esférico até um bloco elástico de 32 nós — proporcionam um currículo estruturado para estudantes de pós-graduação em mecânica computacional.

**Palavras-chave:** dinâmica multicorpo, Formulação de Lagrange Aumentada, parâmetros de Euler, corpos flexíveis, Python, ensino de engenharia, software de código aberto

---

## 1. Summary

ToyDIM (*Toy Dynamics in Multibody*) is an open-source Python library that implements a complete multibody dynamics simulation pipeline. It targets advanced undergraduate and graduate students who need to understand not only how to operate a simulation tool, but also why it works: how equations of motion are assembled, how constraints are enforced, how rotation singularities are avoided, and how the saddle-point linear system is solved at each time step.

The library is written entirely in Python (≥ 3.9) using NumPy [1] and SciPy [2] and requires no compiled extensions. It is a faithful port of an existing MATLAB implementation (`ToyDIMtools`), which provides students with an additional cross-reference resource and the opportunity to compare Python and MATLAB implementations of the same algorithm side-by-side.

ToyDIM covers:
- **Rigid-body dynamics** with six constraint joint types (spherical, revolute, prismatic, and their variants) and a ground-fixing constraint;
- **Flexible-body dynamics** via lumped finite-element nodes connected by axial springs;
- **Elastic-network springs** between rigid bodies for harmonic-chain and lattice models;
- **Contact detection** using a voxel-grid broad phase and Hunt–Crossley normal force [3];
- **Baumgarte stabilisation** for long-time integration of constrained systems [4];
- **Visualization** helpers and 3-D animation via Matplotlib.

The source code, documentation, and all examples are available at the project repository: https://github.com/CarlosMelroLeandro/toydim.

---

## 2. Statement of Need

Multibody dynamics is a cornerstone subject in mechanical and aerospace engineering curricula. Its mathematical core — constrained Lagrangian mechanics, rotation kinematics, and numerical integration of differential-algebraic equations (DAEs) — is notoriously difficult to teach because the gap between theory and implementation is large. Textbooks by Shabana [5], García de Jalón and Bayo [6], and Nikravesh [7] provide rigorous treatments but leave the numerical implementation as an exercise for the reader. As a result, students often reach the end of a semester with theoretical knowledge but no hands-on experience assembling and solving the equations of motion for a non-trivial system.

Three pedagogical needs emerge consistently in this domain:

1. **Transparency.** Students need to see and modify every step: mass-matrix assembly, Jacobian construction, linear solve, and state-vector packing. Black-box tools prevent this.
2. **Progressivity.** A single worked example (the pendulum) is insufficient; students need a ladder from simple to complex — from unconstrained rigid bodies to kinematic chains to flexible structures — within a single, consistent framework.
3. **Accessibility.** The tool should run without a commercial licence, require no compilation, and use a programming language students already know. Python has become the standard language for scientific computing education [1][2], and a pure-Python tool lowers the barrier to entry significantly.

ToyDIM directly addresses all three needs. Its source code is self-documenting — every stage of the `derivatives()` method is clearly commented and maps one-to-one to the equations in standard textbooks. The five included examples form a deliberate pedagogical progression. And the entire stack runs on a standard Python installation with `pip install -e .`.

---

## 3. State of the Field

Several tools exist for multibody dynamics simulation, but none combines transparency, progressivity, and accessibility for teaching purposes.

**Commercial tools** such as MSC ADAMS and MathWorks Simscape Multibody [9] are industrial-grade, GUI-driven packages. They hide their formulations entirely from the user. A student who builds a slider-crank in Simscape may obtain correct results without ever constructing a single constraint Jacobian row — precisely the skill multibody courses aim to develop. Furthermore, their licence costs limit availability in lower-resource institutions.

**MBDyn** [10] is a powerful open-source multibody solver developed at Politecnico di Milano. It is research-grade and capable of handling aeroelastic, rotorcraft, and wind turbine problems. However, its input language is a domain-specific scripting format, and its source code (C++) is not intended to be read as course material. MBDyn is an excellent production tool but a poor pedagogical instrument.

**PyDy** [8], built on SymPy, takes a different approach: it derives equations of motion symbolically, which is elegant for small systems but becomes computationally expensive and difficult to debug for larger models. PyDy's output is symbolic expressions that must be lambdified before numerical integration, adding a layer of indirection that can confuse students new to both dynamics and symbolic computation.

**OpenSim** [11] is an excellent open-source tool for musculoskeletal modelling, but it is domain-specific (biomechanics) and its Python API, while well-documented, wraps a large C++ engine that is opaque to the learner.

ToyDIM occupies a gap in this landscape: it is fully numerical (no symbolic layer), entirely Python, and small enough (~600 lines of core code across five modules) that a student can read the complete implementation in a single afternoon. Table 1 summarises the comparison.

**Table 1.** Comparison of multibody dynamics tools for teaching.

| Tool | Open source | Language | Formulation visible | Flexible bodies | Suitable for teaching |
|------|-------------|----------|--------------------|-----------------|-----------------------|
| MSC ADAMS | No | GUI | No | Yes | No |
| Simscape Multibody | No | MATLAB/GUI | No | Partial | No |
| MBDyn | Yes | C++ / DSL | No | Yes | Partial |
| PyDy | Yes | Python (symbolic) | Yes | No | Partial |
| OpenSim | Yes | C++ / Python API | No | Yes | Partial |
| **ToyDIM** | **Yes** | **Python (numerical)** | **Yes** | **Yes** | **Yes** |

---

## 4. Software Description

### 4.1 Mathematical Formulation

ToyDIM implements the **Augmented Lagrange Formulation** for constrained multibody systems. At each integration step, the library assembles and solves the following saddle-point system:

$$\begin{bmatrix} \mathbf{M} & \mathbf{D}^T \\ \mathbf{D} & \mathbf{0} \end{bmatrix} \begin{bmatrix} \ddot{\mathbf{q}} \\ \boldsymbol{\lambda} \end{bmatrix} = \begin{bmatrix} \mathbf{f} \\ \boldsymbol{\gamma} - 2\alpha\dot{\boldsymbol{\Phi}} - \beta^2\boldsymbol{\Phi} \end{bmatrix}$$

where **M** is the global mass matrix, **D** is the constraint Jacobian, **λ** are the Lagrange multipliers (constraint reaction forces), **f** is the generalised force vector, **Φ** is the constraint violation vector, and **γ** is the quadratic-velocity term. The Baumgarte stabilisation terms $-2\alpha\dot{\boldsymbol{\Phi}} - \beta^2\boldsymbol{\Phi}$ [4] prevent the numerical drift of constraint equations during long integrations, with default parameters $\alpha = \beta = 5$.

The system is solved using Tikhonov regularisation to handle near-singular configurations arising from over-determined constraint sets (e.g., the cross-product revolute joint produces three equations but only two are linearly independent). This is an important implementation detail that students encounter in practice but rarely read about in textbooks.

### 4.2 Rotation Representation

All rotations are represented by **Euler parameters** (unit quaternions) $\mathbf{p} = [e_0, e_1, e_2, e_3]$ with $\|\mathbf{p}\| = 1$. The rotation matrix mapping body-frame vectors to the global frame is:

$$\mathbf{A}(\mathbf{p}) = 2\begin{bmatrix} e_0^2 + e_1^2 - \tfrac{1}{2} & e_1 e_2 - e_0 e_3 & e_1 e_3 + e_0 e_2 \\ e_1 e_2 + e_0 e_3 & e_0^2 + e_2^2 - \tfrac{1}{2} & e_2 e_3 - e_0 e_1 \\ e_1 e_3 - e_0 e_2 & e_2 e_3 + e_0 e_1 & e_0^2 + e_3^2 - \tfrac{1}{2} \end{bmatrix}$$

This avoids the gimbal-lock singularity inherent in Euler-angle representations, a concept that is most clearly understood when students implement it themselves. The quaternion is re-normalised at the start of each `derivatives()` call to prevent norm drift.

### 4.3 State Vector and Equations of Motion

Each rigid body contributes 13 scalar states: $[\mathbf{r}(3), \mathbf{p}(4), \dot{\mathbf{r}}(3), \boldsymbol{\omega}^P(3)]$, where **r** is the global centre-of-mass position, **p** the unit quaternion, $\dot{\mathbf{r}}$ the global linear velocity, and $\boldsymbol{\omega}^P$ the angular velocity expressed in the body's principal frame. Each free finite-element node on a flexible body adds 12 states: $[\boldsymbol{\delta}^P(3), \boldsymbol{\omega}^P(3), \dot{\boldsymbol{\delta}}^P(3), \dot{\boldsymbol{\omega}}^P(3)]$ representing displacements and velocities from equilibrium in the principal frame.

### 4.4 Architecture

The library is structured in five Python modules:

- `body.py` — dataclasses for `RigidBody`, `BodyGeometry`, `Point`, `BodyVector`, `FlexNode`, and `Motor`;
- `joint.py` — seven constraint classes plus a factory function `make_joint()`;
- `system.py` — `MultibodySystem`: assembly, integration, and result extraction (~600 lines);
- `math_utils.py` — pure mathematical primitives (`rotation_matrix`, `euler_local`, `skew`, etc.);
- `contact.py` — voxel-grid broad phase and Hunt–Crossley contact mechanics [3].

The deliberate separation of these concerns mirrors the pedagogical structure of textbook chapters: kinematics (rotation, point kinematics), kinetics (mass matrix, forces), constraints (Jacobian, stabilisation), and numerical integration.

Integration uses `scipy.integrate.solve_ivp` [2] with an adaptive-step Runge–Kutta method (default: RK45). Stiff configurations (high stiffness, dense flexible meshes) can switch to `Radau` or `BDF` by changing a single argument.

---

## 5. Illustrative Examples

ToyDIM ships with five runnable examples of increasing complexity, each addressable as `python -m toydim.examples.<name>`. Three are described here to illustrate the pedagogical progression.

### 5.0 Minimal Working Example

The following self-contained script (15 lines) illustrates the complete workflow — body definition, joint assembly, integration, and result extraction — for a single-rod spherical pendulum:

```python
import numpy as np
from toydim import MultibodySystem, RigidBody, BodyGeometry, FixJoint, SphericalJoint

sys_ = MultibodySystem()
sys_.set_gravity([0., 0., -9.81])

ground = RigidBody('Ground', BodyGeometry(1., np.eye(3)),
                   np.zeros(3), np.array([1.,0.,0.,0.]), np.zeros(3), np.zeros(3))
ground.add_point('P1', np.array([0., 0., 0.]))

rod = RigidBody('Rod', BodyGeometry(1., np.diag([1/12, .5, 1/12])),
                np.array([0., 0.5, 0.]), np.array([1.,0.,0.,0.]), np.zeros(3), np.zeros(3))
rod.add_point('P1', np.array([0., -0.5, 0.]))

sys_.add_body(ground); sys_.add_body(rod)
sys_.add_joint(FixJoint('Fix', body_1='Ground'))
sys_.add_joint(SphericalJoint('J1', body_1='Ground', body_2='Rod', point='P1'))

result = sys_.run(t_span=(0., 5.), dt=0.01)
print("Final CoM z:", result['Rod']['r'][-1, 2])   # expected ≈ 0 (periodic)
print("Max ‖Φ‖:", result['err'].max())              # expected < 1e-4
```

This pattern — `add_body` → `add_joint` → `run` → `result[name]` — is identical for all systems in the library, from the pendulum to a 32-node elastic block.

**Figure 1** shows the output of this script: the rod CoM traces a spherical arc in the YZ plane (left panel) and the constraint violation $\|\Phi\|$ remains below $10^{-5}$ throughout the simulation (right panel), confirming that Baumgarte stabilisation is effective for long-time integration with $\alpha = \beta = 5$.

> *[Figure 1: Left — spherical-pendulum CoM trajectory in the YZ plane (5 s, dt = 0.01 s). Right — constraint error $\|\Phi\|$ vs ODE evaluation step (log scale). Generated by `toydim/examples/rods_spherical.py`.]*

### 5.1 Spherical Pendulum — Introducing Constraints

```
python -m toydim.examples.rods_spherical
```

The simplest non-trivial system: a chain of three cylindrical rods linked by spherical joints and attached to a fixed ground body. The setup requires the student to:

1. Define `BodyGeometry` with mass and the principal-frame inertia tensor $J^P = \mathrm{diag}[I_{xx}, I_{yy}, I_{zz}]$;
2. Specify initial positions in a geometrically consistent configuration;
3. Attach named **points** to each body at joint locations in the local frame;
4. Add `SphericalJoint` objects that enforce $\mathbf{r}_{P,i} = \mathbf{r}_{P,j}$ (3 constraints per joint).

The result demonstrates conservation of energy (verified by plotting speed versus time) and the effect of Baumgarte parameters on constraint error. Students learn how constraint drift manifests when $\alpha = \beta = 0$ and how it is suppressed with the default $\alpha = \beta = 5$.

This example directly corresponds to Section 7.4 of García de Jalón and Bayo [6], allowing students to compare their Python simulation output with the textbook reference solution.

### 5.2 Slider-Crank with Motor — Kinematic Chains and Actuation

```
python -m toydim.examples.slider_crank
```

A motor-driven slider-crank mechanism: a crank (C1), a connecting rod (C2), and a slider (C3) constrained to translate along the y-axis. This example introduces:

- **RevoluteJoint2**: five-constraint revolute formulation using dot-product conditions, which avoids the rank deficiency of the cross-product formulation;
- **FixSlideJoint**: five constraints fixing everything except translation along the local z-axis;
- **Motor**: a local-frame force applied at a named point, implementing $\mathbf{f}_b \mathrel{+}= \mathbf{A}(\boldsymbol{\epsilon}^P + \mathbf{f}_{\mathrm{local}})$;
- **Initial consistency**: initial conditions for a constrained mechanism cannot be chosen arbitrarily; they must satisfy all constraint equations at $t = 0$. The example includes pre-computed initial conditions that students can verify.

The output — slider displacement $y(t)$ and velocity $\dot{y}(t)$ — can be compared analytically for simple crank geometries, providing a quantitative validation exercise.

### 5.3 Elastic Rod with Flexible Body — Finite-Element Nodes

```
python -m toydim.examples.elastic_rod_16
```

A flexible rod modelled as a chain of 16 lumped finite-element nodes, with both ends pinned. This example introduces the `FlexNode` abstraction and the key conceptual steps for flexible-body modelling:

1. **Principal frame computation**: the body's inertia tensor must be diagonalised, and all node equilibrium positions $\mathbf{x}^P_k$ expressed in the resulting principal frame via $\mathbf{x}^P_k = \mathbf{V}^T(\mathbf{x}^{(0)}_k - \bar{\mathbf{r}})$, where **V** are the eigenvectors and $\bar{\mathbf{r}}$ the centre of mass;
2. **Spring topology**: each `FlexNode` lists its neighbours; the stiffness matrix **G** is assembled from rank-1 outer products $k_s\, \mathbf{d}\mathbf{d}^T / \|\mathbf{d}\|^2$ along each spring direction;
3. **Coupled mass matrix**: the flexible body produces off-diagonal coupling blocks between the body's reference-frame DOFs and each node's DOFs in the global mass matrix **M**.

An axial perturbation at the midpoint node (node 8) excites spring oscillations with analytical period $T = 2\pi/\sqrt{k/m}$, providing a closed-form validation. Students can directly read the stiffness assembly code in `system.py:_build_stiffness()` (≈ 20 lines) and map each line to the corresponding matrix element.

The library also includes a 4×4 elastic surface (`elastic_surface`) and a 4×4×2 elastic block (`elastic_block`) as natural extensions of the rod example, bringing flexible-body DOF counts to 45 and 93 respectively and providing a preview of FEM scalability considerations.

---

## 6. Discussion

### 6.1 Pedagogical Advantages

ToyDIM's principal pedagogical strength is **direct correspondence between code and theory**. The `derivatives()` method in `system.py` is structured in seven numbered stages that map precisely to the seven steps of a standard ALF lecture: reset forces → update kinematics → apply external forces → assemble **M** and **f** → assemble **D**, **Φ**, and **γ** → solve the saddle-point system → extract accelerations. A student reading this method while following a textbook chapter will find every symbol in the text as a Python variable.

The **progressive example curriculum** supports a spiral approach to learning: the pendulum establishes joints and constraint enforcement; the slider-crank adds revolute kinematics, mechanism consistency, and actuation; the elastic rod introduces flexible DOFs and the coupling between rigid-body reference frames and node deformations. Each step adds one concept while reusing all prior ones within the same framework.

The **MATLAB–Python bridge** is a secondary but significant advantage. Because ToyDIM is a direct port of `ToyDIMtools`, instructors can assign exercises that require students to implement a feature in one language and verify it in the other, deepening understanding of how the same mathematical structure maps onto different syntactic traditions.

### 6.2 Limitations

Several limitations should be acknowledged.

ToyDIM uses a **dense linear algebra stack**: the mass matrix and saddle-point system are assembled as dense NumPy arrays. For systems with more than approximately 50 bodies or 200 flexible nodes, memory and computation time grow as $O(n^2)$ and $O(n^3)$ respectively, making it unsuitable for large-scale production simulations. This is a deliberate design choice — sparse matrix handling adds complexity that obscures the pedagogical purpose — but students should be made aware of the scalability boundary.

The **flexible-body formulation** uses a lumped-mass, linear-spring model that is not equivalent to a standard FEM discretisation of a continuum. It captures qualitative behaviour (spring oscillation, wave propagation along a chain) but does not reproduce FEM convergence properties. For courses that focus on FEM accuracy, a different tool would be more appropriate.

The current implementation lacks **damping models** for internal structural dissipation in flexible bodies. The Baumgarte terms provide constraint stabilisation, and the Hunt–Crossley model provides contact dissipation, but there is no Rayleigh damping or material viscosity for the spring network. This is an explicit invitation for student extension projects.

### 6.3 Future Work

Planned extensions include: sparse matrix support for large flexible meshes; generalised-$\alpha$ integration for improved energy conservation; additional joint types (universal, cylindrical); and an interactive Jupyter widget for real-time parameter adjustment during simulation. Contributions from course instructors and students are welcomed via the project repository.

---

## 7. Acknowledgements

The MATLAB implementation `ToyDIMtools`, from which ToyDIM was ported, provided the algorithmic foundation. The author thanks the developers of NumPy [1], SciPy [2], and Matplotlib for providing the scientific Python stack on which this work depends.

## Data Availability Statement

The ToyDIM source code, all five example scripts, a Jupyter notebook demonstrating the spherical pendulum, and this paper's source file are available in the project repository. No proprietary data were used.

## Author Contributions

Conceptualisation, implementation, documentation, and manuscript preparation: Leandro (sole author).

## Conflicts of Interest

The author declares no conflicts of interest.

## Funding

This work received no external funding.

## AI Usage Disclosure

This manuscript was drafted with the assistance of Claude (Anthropic), used as a writing and structuring tool. All technical content, code, and scientific claims are the author's own.

---

## References

[1] C. R. Harris et al., "Array programming with NumPy," *Nature*, vol. 585, pp. 357–362, 2020. doi: 10.1038/s41586-020-2649-2.

[2] P. Virtanen et al., "SciPy 1.0: fundamental algorithms for scientific computing in Python," *Nature Methods*, vol. 17, no. 3, pp. 261–272, 2020. doi: 10.1038/s41592-019-0686-2.

[3] K. H. Hunt and F. R. E. Crossley, "Coefficient of restitution interpreted as damping in vibroimpact," *ASME J. Appl. Mech.*, vol. 42, no. 2, pp. 440–445, Jun. 1975. doi: 10.1115/1.3423596.

[4] J. Baumgarte, "Stabilization of constraints and integrals of motion in dynamical systems," *Comput. Methods Appl. Mech. Eng.*, vol. 1, pp. 1–16, 1972. doi: 10.1016/0045-7825(72)90018-7.

[5] A. A. Shabana, *Dynamics of Multibody Systems*, 5th ed. Cambridge University Press, 2020. ISBN: 9781108485647.

[6] J. García de Jalón and E. Bayo, *Kinematic and Dynamic Simulation of Multibody Systems: The Real-Time Challenge*. Springer, 1994. ISBN: 9780387940960.

[7] P. E. Nikravesh, *Computer-Aided Analysis of Mechanical Systems*. Prentice-Hall, 1988. ISBN: 9780131642201.

[8] G. Gede, D. L. Peterson, A. S. Nanjangud, J. K. Moore, and M. Hubbard, "Constrained multibody dynamics with Python: from symbolic equation generation to publication," in *Proc. ASME 2013 IDETC/CIE*, paper DETC2013-13470, 2013. doi: 10.1115/DETC2013-13470.

[9] MathWorks, "Simscape Multibody," MathWorks, Natick, MA, USA. [Online]. Available: https://www.mathworks.com/products/simscape-multibody.html. [Accessed: Jun. 2026].

[10] P. Masarati, M. Morandini, and P. Mantegazza, "An efficient formulation for general-purpose multibody/multiphysics analysis," *J. Comput. Nonlinear Dyn.*, vol. 9, no. 4, p. 041001, 2014. doi: 10.1115/1.4025628.

[11] S. L. Delp et al., "OpenSim: open-source software to create and analyze dynamic simulations of movement," *IEEE Trans. Biomed. Eng.*, vol. 54, no. 11, pp. 1940–1950, 2007. doi: 10.1109/TBME.2007.901024.
