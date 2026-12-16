# StructuraFEA

**CI on `main`** [![Engineering verification on main](https://github.com/hastanelvan/StructuraFEA/actions/workflows/verify.yml/badge.svg?branch=main)](https://github.com/hastanelvan/StructuraFEA/actions/workflows/verify.yml)

Solve static cantilever bending in Python or explore it in the Streamlit dashboard. Apply a tip force, a uniform transverse load, or both, then compare finite element results with closed-form solutions.

[Installation](#quick-start) · [Python API](#python-api) · [Verification](#verification) · [Limitations](#limitations)

![StructuraFEA dashboard showing the steel cantilever benchmark, deformed beam, 1.62 mm peak displacement, and clamp reactions](docs/images/dashboard-overview.png)

## Quick Start

The [standalone solver](pyproject.toml) requires **Python 3.10+**. The dashboard, visualization and full test suite require **Python 3.11+** for Pillow 13. See [tested versions and platforms](#verification).

[Download the source ZIP](https://github.com/hastanelvan/StructuraFEA/archive/refs/heads/main.zip) and extract it, or clone the repository with Git.

```sh
git clone https://github.com/hastanelvan/StructuraFEA.git
```

Open a terminal in the extracted or cloned project folder containing `pyproject.toml` and `app.py`. Check your Python version with `py --version` on Windows or `python3 --version` on Linux and macOS. Create the environment once and repeat only the activation command in new terminals.

**Windows (PowerShell)**

```powershell
py -m venv .venv
.\.venv\Scripts\Activate.ps1
```

If PowerShell restricts activation, skip the second command and replace `python` below with `& .\.venv\Scripts\python.exe`.

**Linux or macOS (Bash or Zsh)**

```sh
python3 -m venv .venv
. .venv/bin/activate
```

### Choose an installation

Run one command from the project root with the environment active.

| Use | Install | Next step |
| --- | --- | --- |
| Standalone solver | `python -m pip install .` | [Try the Python API](#python-api) |
| Interactive dashboard | `python -m pip install ".[dashboard]"` | [Launch the dashboard](#launch-the-dashboard) |
| Figures and CSVs | `python -m pip install ".[visualization]"` | [Export the benchmark](#benchmark-exports) |
| Contributors | `python -m pip install ".[dashboard,test]"` | [Run pytest and Ruff](#run-the-checks) |

To reproduce the audited Windows environment, use the [optional constrained installation](#reproduce-the-windows-environment) in place of the contributor command.

### Launch the dashboard

Run Streamlit from the project root so it can find `app.py` and the local configuration.

```sh
python -m streamlit run app.py --server.address=127.0.0.1
```

Open the address Streamlit prints, usually `http://127.0.0.1:8501`. **Keep the terminal open** while using the dashboard. Press `Ctrl+C` to stop it. The [project configuration](.streamlit/config.toml) binds the server to loopback and disables usage statistics.

## Python API

Start `python` in the active environment and paste this example. It uses the standalone solver and the [four-element benchmark](#reproduce-the-benchmark) in SI units. A negative load acts downward.

```python
from structura_fea import BeamGeometry, Material, RectangularSection, solve_cantilever

beam = BeamGeometry(
    length=1.5,
    material=Material(young_modulus=200e9),
    section=RectangularSection(width=0.03, height=0.05),
)
fem = solve_cantilever(beam, n_elements=4, distributed_load=-160.0)
reactions = fem.support_reactions
print(f"Tip displacement {fem.displacement(beam.length) * 1000:.6f} mm")
print(f"Clamp force {reactions.force:+.0f} N")
print(f"Clamp moment {reactions.moment:+.0f} N·m")
```

Expected output

```text
Tip displacement -1.620000 mm
Clamp force +240 N
Clamp moment +180 N·m
```

See the [analytical examples](docs/analytical.md#reference-benchmarks) for stress and separate load cases, or [compare finite element and analytical fields](docs/finite_elements.md#comparison-with-the-analytical-solution) along the beam.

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

## Verification

**Local Windows checks.** At commit `d3ace19`, all 150 tests passed locally on Windows x64 with CPython 3.15.2.

**v1.0.0 verification.** The [release audit](docs/release_audit.md#compatibility-and-executed-checks) recorded 148 passing tests on Windows x64 with CPython 3.11.18, 3.13.18 and 3.15.2. The solver-only installation passed 129 applicable tests on CPython 3.10.22. A [local rerun of v1.0.0](docs/release_audit.md#post-publication-verification) on CPython 3.15.2 passed all 148 tests, `pip check` and both Ruff checks.

**Hosted CI.** On 29 November 2026, all eight GitHub Actions jobs passed for both the [`main` branch](https://github.com/hastanelvan/StructuraFEA/actions/runs/46289612548) and the [`v1.0.0` tag](https://github.com/hastanelvan/StructuraFEA/actions/runs/46290079352) at [commit `72098c7`](https://github.com/hastanelvan/StructuraFEA/commit/72098c72bdab1de19c1239197cfd786a3d9d4a28). On Windows and Ubuntu, the [workflow](.github/workflows/verify.yml) ran the solver subset on Python 3.10 and the full suite on 3.11, 3.13 and 3.15. macOS remains unverified.

### Reproduce the Windows environment

The [optional constraints](constraints-windows-py315.txt) pin the dependency versions audited on **Windows x64 with CPython 3.15.2**. Activate a fresh environment with that interpreter before running these commands. For other Python versions or platforms, use the [regular installation commands](#choose-an-installation) so pip can select compatible packages.

```powershell
python -m pip install -c constraints-windows-py315.txt ".[dashboard,test]"
python -m pip check
```

### Run the checks

After the contributor installation, run the full suite from the project root. Use a fresh temporary directory for each run.

**PowerShell**

```powershell
$base = ".pytest_temp_" + [guid]::NewGuid().ToString("N")
python -m pytest -v -p no:cacheprovider --basetemp "$base"
```

**Bash or Zsh**

```sh
base=$(mktemp -d .pytest_temp_XXXXXXXX) &&
    python -m pytest -v -p no:cacheprovider --basetemp "$base"
```

Check dependencies, lint and formatting in either shell.

```sh
python -m pip check
python -m ruff check .
python -m ruff format --check .
```

### Benchmark exports

From the project root, print the [verification table](docs/verification.md#measured-results) with the solver installed. The second command also requires the visualization, dashboard or contributor installation.

```sh
python -X utf8 -m examples.verify_cantilever
python -m examples.scientific_visualization --output build/benchmark-results
```

The generator creates eight PNGs and four CSVs under the Git-ignored `build/` directory. Keep `--output` in the command to preserve the [committed benchmark archive](results/phase6/), which is the script's default destination.

## Repository architecture

| Path | Responsibility |
| --- | --- |
| `structura_fea/` | Materials, geometry, analytical model, element operators, sparse assembly, solved fields, field sampling and energy-error integration |
| `dashboard/` and `app.py` | Engineering-unit conversion, extrema, chart data, downloads and Streamlit interface |
| `examples/` | Independent rational benchmark, mesh convergence study and reproducible export scripts |
| `tests/` | Solver verification, scientific export checks and dashboard interaction tests |
| `results/phase6/` | Eight benchmark PNGs and four machine-readable CSVs |
| `docs/` | Derivations, verification tables, convergence measurements and release audit |
| `.github/workflows/` | Pytest and Ruff checks for Windows and Linux |

## Dashboard screenshots

**Bending stress.** Compare the finite element and analytical top-fiber stress, then inspect the stress across the depth at a selected station.

![Dashboard bending-stress view comparing the curvature-based and analytical results along the beam and through the cross-section](docs/images/dashboard-bending-stress.png)

**Mesh refinement.** Inspect the interior displacement error at $x=L/3$ over seven meshes and compare both error measures in the table.

![Dashboard refinement plot and table showing displacement and energy errors under uniform load](docs/images/dashboard-mesh-refinement.png)

More dashboard views include [material selection](docs/images/dashboard-materials.png), [displacement comparison](docs/images/dashboard-displacement.png), and [theory and verification in v1.0.0](docs/images/dashboard-theory.png).

## Limitations

The model assumes a straight, slender, prismatic beam, linear elasticity, static transverse loads, small rotations and an ideal clamp. It omits shear deformation, local stress concentrations, plasticity, dynamics and geometric nonlinearity. The dashboard flags short beams, large deflections and large slopes. Those heuristics do not establish a design allowable. Relative error is undefined at a zero reference. Finite precision limits the accuracy of very fine meshes.

Verification compares computed results with closed-form solutions and independent polynomial and equilibrium checks. Experimental validation remains open. A comparison with a commercial solver is planned separately.

## Development disclosure

AI tools assisted with implementation, testing, and documentation. The verification record is based on executed tests and reproducible benchmarks with independently derived reference values. [Verification evidence](docs/verification.md) · [Release audit](docs/release_audit.md)

## License

StructuraFEA is distributed under the BSD 3-Clause License. Third-party dependencies are installed separately and retain their own licenses and bundled notices. [Project license](LICENSE) · [Dependency licensing review](docs/release_audit.md#dependency-and-licensing-review)

## References

- TU Delft, *Computational Modelling*, Euler–Bernoulli beam elements, weak form and Hermite interpolation. [Chapter](https://teachbooks.tudelft.nl/computational-modelling/structural_linear/euler_bernouilli.html)
- University of Illinois Urbana-Champaign, TAM 251 equation sheet, cantilever elastic curves and rotations. [Equation sheet](https://mechref.engr.illinois.edu/sol/FormulaSheet.pdf)
