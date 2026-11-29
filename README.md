# StructuraFEA v1.0.0

StructuraFEA is a Python finite element solver and interactive Streamlit dashboard for static cantilever bending. It connects element formulation, sparse assembly, stress recovery, and numerical verification in a reproducible engineering example.

The solver handles a tip force, a uniform transverse load, or combined loading. Independent closed-form solutions and **148 automated tests** verify the implementation. The uniform-load benchmark demonstrates fourth-order displacement convergence at an interior point and second-order convergence in the energy norm.

![StructuraFEA dashboard showing the steel cantilever benchmark, deformed beam, 1.62 mm peak displacement, and clamp reactions](docs/images/dashboard-overview.png)

## Model and features

- A two-node Euler–Bernoulli element carries transverse displacement and rotation at each node. The solver assembles the stiffness and consistent load vector, enforces the clamp, solves the diagonally scaled sparse system, and checks free-row equilibrium.
- The dashboard accepts steel, aluminium, titanium, or custom stiffness, rectangular dimensions, signed loads and 1–64 elements. It reports displacement extrema, tip rotation, fiber stress, clamp reactions, section inertia, rigidity, and degrees of freedom.
- Interactive plots compare the analytical and FE displacement, rotation, internal forces and bending stress. A selectable section shows stress through the depth. The response and convergence views provide numerical CSV downloads and the selected response field is available as a 300 dpi PNG.

## Mathematical background

The coordinate $x$ runs from the clamp to the tip. Positive loads and displacement act upward, and positive rotation is counterclockwise. With rectangular width $b$, depth $d$, constant modulus $E$, tip force $P$ and uniform load $q$,

$$
I=bd^3/12,\qquad EI w''''=q,\qquad w(0)=w'(0)=0.
$$

On the right face of the inboard segment, $M=EI w''$, $V=-M'$, $M(L)=0$ and $V(L^-)=P$. The analytical tip displacement is $PL^3/(3EI)+qL^4/(8EI)$. FE fiber stress follows from curvature, $\sigma_{xx}=-Ey w_h''$, with tension positive. Equilibrium recovery includes the load between the cut and the element end and therefore also captures the quadratic moment under uniform loading. Calculations use SI units internally. [Analytical formulation](docs/analytical.md) · [Element and assembly derivation](docs/finite_elements.md)

## Install and launch locally

Run from the repository root. For the audited Windows x64 setup, use CPython 3.15.2. Create a virtual environment on a fresh checkout, or use the existing `.venv`.

```powershell
py -3.15 -m venv .venv
& .\.venv\Scripts\python.exe -m pip install -c constraints-windows-py315.txt ".[dashboard,test]"
& .\.venv\Scripts\python.exe -m pip check
& .\.venv\Scripts\python.exe -m streamlit run app.py --server.address=127.0.0.1
```

Open the local address printed by Streamlit, normally `http://127.0.0.1:8501`. The repository config binds the server to loopback and disables usage statistics. The dashboard runs from the source checkout. The installable `structura_fea` package provides the standalone solver.

For another interpreter or platform, create its own virtual environment and run `python -m pip install ".[dashboard,test]"` with that environment active. The full application requires Python 3.11 or newer for Pillow 13. The Windows x64 test suite passed on CPython 3.11.18, 3.13.18 and 3.15.2. The standalone solver installs with `python -m pip install .` and was also verified on CPython 3.10.22. The Windows constraints record the tested CPython 3.15.2 package versions. Other interpreters and platforms resolve their own wheels. [Tested versions and Windows troubleshooting](docs/release_audit.md)

## Reproduce the benchmark

Choose **Reset to benchmark** for a 1.5 m span, 30 mm width, 50 mm depth, 200 GPa modulus, four elements, and a uniform downward load of 160 N/m. This gives $I=3.125\times10^{-7}$ m⁴ and $EI=62{,}500$ N·m².

| Quantity | Analytical | FEM |
| --- | ---: | ---: |
| Tip displacement (mm) | −1.620000 | −1.620000 |
| Tip rotation (rad) | −0.001440 | −0.001440 |
| Clamp force (N) | +240.000 | +240.000 |
| Clamp moment (N·m) | +180.000 | +180.000 |
| Peak fiber stress magnitude (MPa) | 14.400 | 14.250 |
| Displacement at $L/3$ (mm) | −0.28666667 | −0.28656250 |

The rounded tip values agree, while the interior displacement error is **0.000104167 mm** (0.03634%). The coarse mesh underestimates peak fiber stress by **0.150 MPa**. For combined and opposing loads, the largest displacement magnitude can occur inside the span. The dashboard searches the cubic field for this extremum.

### Mesh convergence and verification

![Measured relative displacement and energy errors under uniform load, with fourth- and second-order reference slopes](results/phase6/mesh_convergence.png)

Under uniform loading the exact displacement is quartic. The probe at $L/3$ lies inside an element on every mesh in this study. The energy norm integrates squared curvature error weighted by $EI$ over the span.

| Elements | Absolute displacement error at $L/3$ (m) | Energy error (√J) |
| ---: | ---: | ---: |
| 1 | 2.66667e−5 | 6.57267e−2 |
| 2 | 1.66667e−6 | 1.64317e−2 |
| 4 | 1.04167e−7 | 4.10792e−3 |
| 8 | 6.51042e−9 | 1.02698e−3 |
| 16 | 4.06901e−10 | 2.56745e−4 |
| 32 | 2.54260e−11 | 6.41862e−5 |
| 64 | 1.57114e−12 | 1.60466e−5 |

Successive halvings gave displacement orders of 4.0000–4.0164 and energy orders of 2.0000 to four decimals. A pure tip force has a cubic exact solution and gives little information about the displacement convergence rate. [Reference calculations and tolerances](docs/verification.md) · [Convergence study and eight figures](docs/mesh_convergence.md) · [Full-precision CSV](results/phase6/mesh_convergence.csv)

## Automated checks and exports

From the repository root with the virtual environment active, run the following in PowerShell. Each test run gets its own temporary directory.

```powershell
$base = ".pytest_temp_" + [guid]::NewGuid().ToString("N")
python -m pytest -v -p no:cacheprovider --basetemp $base
python -m ruff check .
python -m ruff format --check .
python -m examples.verify_cantilever
python -m examples.scientific_visualization --output results/phase6
```

The audit recorded **148 passing tests** on Windows, covering analytical oracles, element operators, global assembly, residuals, scaling, invalid inputs, field recovery, exports, and dashboard interactions. [Audit evidence](docs/release_audit.md)

## Repository architecture

| Path | Responsibility |
| --- | --- |
| `structura_fea/` | Materials, geometry, analytical model, element operators, sparse assembly and solved fields |
| `dashboard/` and `app.py` | Engineering-unit conversion, extrema, chart data, downloads and Streamlit interface |
| `examples/` | Independent rational benchmark, error integration and reproducible export scripts |
| `tests/` | Solver verification, scientific export checks and dashboard interaction tests |
| `results/phase6/` | Eight benchmark PNGs and four machine-readable CSVs |
| `docs/` | Derivations, verification tables, convergence measurements and release audit |
| `.github/workflows/` | Pytest and Ruff checks for Windows and Linux |

## Dashboard screenshots

**Bending stress.** Compare the finite element and analytical top-fiber stress, then inspect the stress across the depth at a selected station.

![Dashboard bending-stress view comparing the curvature-based and analytical results along the beam and through the cross-section](docs/images/dashboard-bending-stress.png)

**Mesh refinement.** Inspect the interior displacement error at $x=L/3$ over seven meshes and compare both error measures in the table.

![Dashboard refinement plot and table showing displacement and energy errors under uniform load](docs/images/dashboard-mesh-refinement.png)

More dashboard views include [material selection](docs/images/dashboard-materials.png), [displacement comparison](docs/images/dashboard-displacement.png), and [theory and verification](docs/images/dashboard-theory.png).

## Applicability and roadmap

The model assumes a straight, slender, prismatic beam, linear elasticity, static transverse loads, small rotations and an ideal clamp. It omits shear deformation, local stress concentrations, plasticity, dynamics and geometric nonlinearity. The dashboard flags short beams, large deflections and large slopes. Those heuristics do not establish a design allowable. Relative error is undefined at a zero reference. Finite precision limits the accuracy of very fine meshes.

Verification compares computed results with closed-form solutions and independent polynomial and equilibrium checks. Experimental validation remains open. Commercial solver comparison is planned separately for Project III. Hosted CI results are pending.

## Development disclosure

AI tools assisted with implementation, testing, and documentation. The verification record is based on executed tests and reproducible benchmarks with independently derived reference values. [Verification evidence](docs/verification.md) · [Release audit](docs/release_audit.md)

## License

StructuraFEA is distributed under the BSD 3-Clause License. Third-party dependencies are installed separately and retain their own licenses and bundled notices. [Project license](LICENSE) · [Dependency licensing review](docs/release_audit.md#dependency-and-licensing-review)

## References

- TU Delft, *Computational Modelling*, Euler–Bernoulli beam elements, weak form and Hermite interpolation. [Chapter](https://teachbooks.tudelft.nl/computational-modelling/structural_linear/euler_bernouilli.html)
- University of Illinois Urbana-Champaign, TAM 251 equation sheet, cantilever elastic curves and rotations. [Equation sheet](https://mechref.engr.illinois.edu/sol/FormulaSheet.pdf)
