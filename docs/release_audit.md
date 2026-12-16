# Engineering and release audit

The v1.0.0 audit inspected the analytical and numerical implementations, ran the independent verification suite, and regenerated the scientific outputs. The numerical results below use Windows x64 and CPython 3.15.2. See [post-publication verification](#post-publication-verification) for the subsequent GitHub Actions runs and local rerun.

## Scientific findings

| Quantity or operation | Evidence |
| --- | --- |
| Geometry and reference fields | For a rectangle, $I=bd^3/12$. Integrating $M=P(L-x)+q(L-x)^2/2$ twice with the clamp conditions reproduces the implemented displacement and rotation. The analytical stress uses $-My/I$. Independent tests evaluate reference integrals with rational arithmetic. |
| Element and assembly | The cubic Hermite basis gives $k_e=\int EI B^T B\,dx$ and $f_e=q[h/2,h^2/12,h/2,-h^2/12]^T$. The element has two rigid modes. Tests compare stiffness columns and assembled load entries against exact virtual displacements, including overlapping nodes and the tip force. |
| Supports and reaction signs | Displacement and slope at the clamp are eliminated exactly. The restrained rows of $Kd-f$ return external reactions. For $P=-120$ N and $q=+160$ N/m the clamp moment cancels analytically. The rerun gave $2.98\times10^{-13}$ N·m with the correct force of −120 N. |
| Field recovery | Displacement and slope are continuous. Interpolated curvature determines fiber stress, while cut equilibrium includes distributed loading. At $x=L/8$ under the combined loads, the equilibrium moment was −19.68750000000028 N·m against −19.6875 N·m. FE top stress was 1.500 MPa against 1.575 MPa at that station. |
| Dashboard extrema | The dashboard examines element endpoints and real zeros of the FE slope for peak displacement. Linear element curvature puts peak stress at one of the two element limits and an outer fiber. This captures opposing loads with an interior peak and the zero-load case. |
| Norm and convergence | Three-point Gauss integration exactly integrates the squared quadratic curvature error in exact arithmetic. The seven-mesh rerun reproduced fourth-order interior displacement and second-order energy convergence. At 64 elements the respective errors were $1.57114\times10^{-12}$ m and $1.60466\times10^{-5}$ √J. |

For the default uniform load, the 2-norm condition number of the diagonally scaled free system rose from **1.54 × 10³** at four elements to **8.75 × 10⁷** at 64 elements. Maximum absolute free force/moment residuals rose from **2.73 × 10⁻¹² N / 1.08 × 10⁻¹² N·m** to **4.03 × 10⁻⁸ N / 2.33 × 10⁻¹⁰ N·m**. The solver checks the dimensionless rowwise backward error against $100\epsilon$ using the magnitude of the terms in each equation. This gives a numerical equilibrium check while refinement and analytical references measure field accuracy. [Element equations](finite_elements.md)

The operator tests use machine-epsilon-scaled tolerances and independent exact polynomial columns. Refinement tests allow cancellation when subtracting nearly equal deflections and check energy errors against $|q|h^2\sqrt{L/(720EI)}$. The new nonzero norm cases use relative tolerance $2\times10^{-12}$ and zero absolute floor. The original test tolerances were preserved. [Tolerance rationale](verification.md) · [Mesh-by-mesh results](mesh_convergence.md)

## Software and artifacts

The analytical model and numerical solver share geometry and material types. The dashboard calls the public solver, the field sampler used for the benchmark plots, and the energy-error integrator. UI conversion maps GPa to Pa and millimetres to metres before solving. The 129-station display grid includes both ends. Reported extrema use the element fields directly and can fall between display stations.

The energy-error integrator previously squared curvature values before summing. A $10^{-175}$ N/m uniform load on the benchmark beam produced zero absolute norm and an invalid relative norm despite a representable nonzero answer. Squaring can also overflow for large loads. The corrected integrator accumulates weighted curvature magnitudes with `hypot`. A zero reference now returns an explicitly undefined relative norm without a division warning. The dashboard uses this common routine for every load case. Regression tests exercise zero, tiny and large signed loads.

All eight regenerated PNGs had the same decoded RGB pixels as the committed figures. The span fields (129 rows), stress grid (2,709 rows) and force sweep (9 rows) reproduced the archived numerical data exactly. For the seven-row convergence CSV, the largest relative change over nonzero entries was $6.67\times10^{-16}$ or less after changing the norm accumulation. Zeros and missing first-mesh orders matched. The figures have approximately 300 dpi resolution. [Archived data and figures](../results/phase6/)

## Security and privacy

- **Release files.** The public snapshot uses a reviewed file list and a fresh repository. The privacy review screened for credential patterns, email addresses, local paths and personal metadata. The reviewed snapshot excludes development history, local tooling outputs, environments, caches and secrets.
- **Artifacts and exclusions.** The benchmark PNGs contain Matplotlib software and pixel-density metadata. The dashboard screenshots contain only pixel-density and color-rendering metadata. The four CSVs contain scientific headers, finite numeric data and empty initial order fields.
- **Local service.** The checked configuration binds to `127.0.0.1` and disables Streamlit usage statistics. The effective CORS and XSRF protection settings were both enabled. A headless server using the repository settings answered its health endpoint with HTTP 200 and the TCP listener was on IPv4 loopback. Inputs are numeric controls or fixed choices. Downloads use in-memory data and predefined filenames. There is no application authentication layer for public hosting. [Streamlit configuration reference](https://docs.streamlit.io/develop/api-reference/configuration/config.toml)
- **CI.** The workflow uses a read-only repository token, disables credential persistence on checkout and pins both official actions to commit hashes. It installs the project from a checkout, verifies dependency consistency, then runs Ruff and pytest. Graphics-capable environments run the complete suite. The Python 3.10 job exercises the standalone solver and energy-error checks without installing graphics packages. [Workflow](../.github/workflows/verify.yml)

## Dependency and licensing review

The core uses NumPy and SciPy. The optional dashboard adds Matplotlib, Streamlit, Altair and pandas. Tests also use pytest, Pillow and Ruff. Scientific dependencies are installed separately through pip. The core wheel contains the solver, while examples, app entry point and project configuration run from the checkout.

| Components reviewed | License information in the installed distributions |
| --- | --- |
| NumPy 2.5.5, SciPy 1.18.1 | BSD-family project licenses with additional bundled notices. The NumPy metadata lists BSD-3-Clause, 0BSD, MIT, Zlib and CC0-1.0. The SciPy Windows wheel lists OpenBLAS, LAPACK and GCC runtime components, including the GCC runtime exception. |
| pandas 3.1.1, Altair 6.3.0 | BSD-3-Clause |
| Matplotlib 3.11.2 | Matplotlib's PSF-derived license agreement and bundled notices |
| Streamlit 1.67.0 | Apache-2.0 |
| pytest 9.2.0, Ruff 0.17.6, Pillow 13.0.0 | MIT for pytest and Ruff, MIT-CMU for Pillow |
| Transitive components | Examples include Apache-2.0 for PyArrow and MPL-2.0 for the certifi certificate bundle. Binary redistribution requires reviewing the actual wheels and accompanying notices for the target platform. |

A version-specific PyPI advisory lookup for all **47** runtime and test pins returned **zero published, non-withdrawn entries** at audit time. This covers the service's records for the installed versions. It does not establish the absence of vulnerabilities in Python, the operating system, bundled native components, or transitive dependencies resolved on other platforms.

The Python 3.10 compatibility run resolved 22 additional or different dependency versions. Pillow 12.3.0 was the only one flagged by the same lookup. One advisory covers excessive memory consumption when parsing TIFF/EXIF metadata. StructuraFEA accepts numerical inputs and exports generated images. The graphics extras now require Pillow 13 or newer, so the supported dashboard installation needs Python 3.11 or newer. The core solver has no image dependency. [Pillow advisory and fixed release](https://github.com/advisories/GHSA-wqgw-9xfh-qf2g)

The full Python 3.11 installation differed from the Windows 3.15 constraints in four packages. PyPI returned no non-withdrawn advisory entries for contourpy 1.3.3, NumPy 2.4.6, SciPy 1.17.1 or Uvicorn 0.55.0. Uvicorn was also the only version difference in the Python 3.13 installation.

**Project license.** StructuraFEA adopts BSD-3-Clause. The release contains original project files and scientific outputs. Package dependencies are installed separately with their upstream licensing notices. Preserve the notices for any dependency binaries redistributed in a downstream bundle. [StructuraFEA license](../LICENSE)

## Compatibility and executed checks

| Check | Result |
| --- | --- |
| Baseline suite in existing Windows environment | 145 passed, 0 failed |
| Final suite with three additional regressions | 148 passed, 0 failed in 14.36 s |
| New isolated Windows environment, same CPython 3.15.2 and constrained dependencies | Installation and `pip check` succeeded. All 148 tests passed in 10.82 s on the final package metadata. An isolated import of the installed solver wheel reproduced −0.0016200000000000177 m tip displacement. |
| Windows CPython 3.10.22 | Before the Pillow floor, the compatibility experiment passed all 148 tests with SciPy 1.15.3 and Streamlit 1.65.0. The final solver-only installation passed its dependency check and all 129 applicable tests in 5.30 s. |
| Windows CPython 3.11.18 | Fresh installation of the final dashboard and test extras with NumPy 2.4.6, SciPy 1.17.1, Streamlit 1.67.0 and Pillow 13.0.0. Dependency check passed. All 148 tests passed in 18.19 s. Ruff lint and format checks passed. |
| Windows CPython 3.13.18 | Freshly resolved full environment with SciPy 1.18.1, Streamlit 1.67.0 and Pillow 13.0.0. All 148 tests passed in 27.00 s. |
| Ruff lint and formatting | Both `ruff check .` and `ruff format --check .` passed. |
| GitHub Actions targets at audit time | The workflow specified Windows and Ubuntu with Python 3.10 (solver), 3.11, 3.13 and 3.15 (full). Hosted results were unavailable during the audit. macOS was untested. |

Each suite used a fresh project-local base directory and disabled the pytest cache provider. The constraints file pins the tested runtime and test distributions for Windows x64/CPython 3.15.2. Build tools and wheel hashes are outside its scope. The lower Python bound reflects language features in the source. The pinned NumPy and SciPy builds require Python 3.12 or newer. Other interpreters use the general dependency ranges. [Windows constraints](../constraints-windows-py315.txt)

**Windows application control.** The earlier failing run stopped during collection while loading SciPy's native `_flapack.cp315-win_amd64.pyd` extension. The Windows Code Integrity log recorded event 3077. The project owner manually disabled Smart App Control during troubleshooting. The passing Windows runs establish compatibility in the tested environment. Compatibility with Smart App Control enabled remains unverified. If a policy blocks a wheel, record the event and wheel version and consult the system administrator about a policy-approved distribution. [Microsoft Smart App Control overview](https://learn.microsoft.com/en-us/windows/apps/develop/smart-app-control/overview)

## Publication decision

The tests verify the implementation against the documented analytical and numerical benchmarks. Experimental validation, external solver comparison, and public multiuser deployment remain outside this evidence.

## Post-publication verification

On 29 November 2026, GitHub Actions completed two successful runs of **Engineering verification** at commit [`72098c72bdab1de19c1239197cfd786a3d9d4a28`](https://github.com/hastanelvan/StructuraFEA/commit/72098c72bdab1de19c1239197cfd786a3d9d4a28).

| Branch or tag | Hosted result |
| --- | --- |
| [`main` branch, run #1](https://github.com/hastanelvan/StructuraFEA/actions/runs/46289612548) | 8 of 8 jobs passed |
| [`v1.0.0` tag, run #2](https://github.com/hastanelvan/StructuraFEA/actions/runs/46290079352) | 8 of 8 jobs passed |

Both runs covered Windows and Ubuntu. Python 3.10 ran the solver subset, excluding `tests/test_dashboard.py` and `tests/test_phase6.py`. Python 3.11, 3.13 and 3.15 ran the full suite. These results apply only to the commit above.

A separate local check of the same commit on Windows x64 with CPython 3.15.2 matched all 47 dependency pins. All 148 tests passed in 15.59 seconds. The dependency check, Ruff lint and Ruff formatting checks also passed.
