# Cantilever fields and mesh convergence

The 64-element solution gave a displacement error of $1.57114\times10^{-12}$ m at $x=0.5$ m and a relative energy-norm error of $4.06901\times10^{-5}$. Halving the element length reduced the displacement error by approximately 16 and the energy-norm error by 4. The four-element field plots show why the recovery method matters even when nodal displacements match to roundoff.

## Benchmark

The straight rectangular cantilever has $L=1.5$ m, width $0.03$ m, depth $0.05$ m, and $E=200$ GPa, giving $EI=62{,}500$ N·m². The field plots and refinement study apply $q=-160$ N/m uniformly over the span with zero tip load. The separate compliance experiment applies nine tip forces from −120 to +120 N at $q=0$. All runs use the existing two-node Euler–Bernoulli element and static solver. Positive displacement and shear point upward, positive slope and section moment are counterclockwise, and positive axial stress is tensile.

With $x$ measured from the clamp, $EIw''''=q$, $w(0)=w'(0)=0$, $M(L)=0$, and $V(L^-)=P$. Under uniform loading alone the analytical references are

$$
V=q(L-x),\quad M=\tfrac12 q(L-x)^2,\quad
w=\frac{qx^2(6L^2-4Lx+x^2)}{24EI},\quad
\theta=w',\quad \sigma_{xx}=-My/I .
$$

## Refinement measurements

The probe stays at $x=L/3$, alternately one-third and two-thirds along its element. For cubic Hermite interpolation of the quartic solution, the point error there is $|q|h^4/(486EI)$ in exact arithmetic. The tip and the mesh nodes can reproduce the analytical solution to roundoff. The interior probe measures the interpolation error that nodal comparisons can miss.

The energy norm measures curvature error over the whole beam,

$$
\|e\|_E=\sqrt{\sum_e\int_e EI\,[M(x)/(EI)-w_h''(x)]^2\,dx}.
$$

The script uses three Gauss points on each element. This integrates the quartic squared error exactly in exact arithmetic. The norm has units of √J. Its relative value divides by the analytical solution norm $\sqrt{\int M^2/(EI)\,dx}$. Independent theoretical checks give $\|e\|_E=|q|h^2\sqrt{L/(720EI)}$ and $\|e\|_E/\|w\|_E=1/(6N^2)$. Each observed order below is $\log_2(e_N/e_{2N})$ for adjacent meshes.

| Elements | Length $h$ (m) | Absolute displacement error (m) | Displacement order | Energy error (√J) | Energy order |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1.5 | 2.66667e−5 | — | 6.57267e−2 | — |
| 2 | 0.75 | 1.66667e−6 | 4.0000 | 1.64317e−2 | 2.0000 |
| 4 | 0.375 | 1.04167e−7 | 4.0000 | 4.10792e−3 | 2.0000 |
| 8 | 0.1875 | 6.51042e−9 | 4.0000 | 1.02698e−3 | 2.0000 |
| 16 | 0.09375 | 4.06901e−10 | 4.0000 | 2.56745e−4 | 2.0000 |
| 32 | 0.046875 | 2.54260e−11 | 4.0003 | 6.41862e−5 | 2.0000 |
| 64 | 0.0234375 | 1.57114e−12 | 4.0164 | 1.60466e−5 | 2.0000 |

At 64 elements the measured displacement was −0.0002866666650955227 m against −0.0002866666666666667 m analytically. Their subtraction and finite-precision solution of the increasingly ill-conditioned system affect the last observed order. The plotted slope guides are anchored to the coarsest measured errors. Full precision values for each mesh, including relative point errors, are in the [convergence CSV](../results/phase6/mesh_convergence.csv).

## Figures and data

| PNG | Quantity and interpretation | CSV |
| --- | --- | --- |
| [Geometry](../results/phase6/geometry.png) | Undeformed axis, deformed centerline and four-element mesh nodes. Only the displayed deflection is magnified, by 100. | [Span fields](../results/phase6/beam_fields.csv) |
| [Displacement](../results/phase6/displacement.png) and [rotation](../results/phase6/rotation.png) | Analytical and interpolated FE fields with signed FE-minus-analytical differences at 129 stations. | [Span fields](../results/phase6/beam_fields.csv) |
| [Shear](../results/phase6/shear.png) and [bending moment](../results/phase6/moment.png) | Section equilibrium recovers the outboard loads. The moment plot also shows the piecewise-linear curvature moment. | [Span fields](../results/phase6/beam_fields.csv) |
| [Bending stress](../results/phase6/bending_stress.png) | Analytical and curvature-based axial stress on a common signed color scale, sampled at 21 depths at each station. The depth axis is enlarged for readability. | [Stress grid](../results/phase6/bending_stress.csv) |
| [Force–displacement](../results/phase6/force_displacement.png) | Separate tip-force solves against $w(L)=PL^3/(3EI)$. At +120 N the FE tip displacement is +0.0021600000000000213 m. | [Force sweep](../results/phase6/force_displacement.csv) |
| [Mesh convergence](../results/phase6/mesh_convergence.png) | Dimensionless relative displacement and energy errors on logarithmic axes. | [Mesh series](../results/phase6/mesh_convergence.csv) |

On the four-element sampling grid, the maximum absolute displacement and rotation differences were $1.31836\times10^{-7}$ m and $1.08147\times10^{-6}$ rad. Equilibrium shear and moment agreed within $1.82\times10^{-12}$ N and $1.60\times10^{-12}$ N·m. The maximum curvature-moment difference was 1.875 N·m, producing a 0.150 MPa extreme-fiber stress error. In particular, the FE top-fiber stress at the free end is −0.150 MPa, where the analytical stress is zero. Grid maxima describe the sampled fields.

The benchmark verifies linear, small-deflection bending for a slender prismatic beam with an ideal clamp. Stress represents longitudinal bending only. Local load introduction, clamp stress concentrations, shear deformation and experimental validation are outside this study. The observed orders apply to the stated uniform meshes, loading, and error measures.

## Reproduction

Use Python 3.11 or newer with the [visualization, dashboard or contributor installation](../README.md#choose-an-installation). From the project root with the virtual environment active, run the generator.

```sh
python -m examples.scientific_visualization --output build/benchmark-results
```

The generator creates the Git-ignored `build/benchmark-results/` directory and writes eight 300 dpi PNGs and four CSVs there. Omitting `--output` would overwrite files in the [committed archive](../results/phase6/). For the full suite and Ruff commands, see [Run the checks](../README.md#run-the-checks).

## Historical verification checkpoint

When the convergence and export checks were introduced, **137 tests passed**. This included the [126 earlier solver checks](verification.md#historical-verification-checkpoint) and 11 checks of convergence, numerical data and image resolution. That run used Python 3.15.2, NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2, pytest 9.2.0 and Ruff 0.17.6. The later [v1.0.0 audit](release_audit.md#compatibility-and-executed-checks) recorded 148 passing tests.
