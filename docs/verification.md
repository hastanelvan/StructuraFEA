# Cantilever verification

## Historical verification checkpoint

The six solver modules below accounted for **126 passing tests** at this early checkpoint, with no failures or skips. The original 78 tests grew to 118, then eight checks of global energy balance and section forces near the clamp brought the total to 126. Four regression cases exposed precision loss in the analytical API before the corrections below. The original tolerances were preserved.

| Test module | Passed | Failed | What it checks |
| --- | ---: | ---: | --- |
| `test_analytical.py` | 33 | 0 | Section properties, closed-form benchmarks, extreme-fiber stress, reactions and input domains |
| `test_mesh_element.py` | 23 | 0 | Mesh topology, cubic reproduction, rigid modes, curvature, consistent loading and invalid element inputs |
| `test_assembly.py` | 8 | 0 | Explicit two-element matrix, clamp elimination, residual rejection and a 32-element solve |
| `test_fem.py` | 14 | 0 | End-to-end fields, traction recovery, mesh refinement and sampling domain |
| `test_cantilever_verification.py` | 42 | 0 | Nodal and interior benchmarks, zero response, scaling, energy balance, cancelling reactions, fiber stress, analytical regressions and invalid solver inputs |
| `test_equilibrium_operators.py` | 6 | 0 | Element symmetry and end tractions, every entry of the global stiffness and load array, and independent free-row residuals |

The [convergence and export checkpoint](mesh_convergence.md#historical-verification-checkpoint) later recorded 137 passing tests. The [v1.0.0 release audit](release_audit.md#compatibility-and-executed-checks) recorded 148.

## Reference problem

The specimen has span $L=1.5$ m, width $b=0.03$ m, bending depth $d=0.05$ m and modulus $E=200$ GPa. Thus $I=bd^3/12=3.125\times10^{-7}$ m⁴ and $EI=62{,}500$ N·m². The table uses four equal elements. The tip case applies $P=-120$ N, the uniform case applies $q=160$ N/m over the span, and the combined case applies both. Positive loads and displacements point upward. Positive slopes and couples are counterclockwise. The root at $x=0$ has zero displacement and slope. The free end has $V(L^-)=P$ and $M(L^-)=0$.

Taking forces and moments of the outboard segment, with $a=L-x$, gives $V=P+qa$ and $M=a(P+qa/2)$. The clamp reactions are $-V(0)$ and $-M(0)$. Integrating $EIw''=M$ with the clamp conditions gives

$$
\theta(x)=\frac{1}{EI}\int_0^x M(s)\,ds,\qquad
w(x)=\frac{1}{EI}\int_0^x (x-s)M(s)\,ds .
$$

The benchmark evaluates both integrals by Simpson's rule in rational arithmetic. The integrands have degree at most three, so the integrals are exact. The oracle obtains $I$ from the specified dimensions and uses no production field, section-property result, element operator or numerical solve. The top-fiber reference uses $\sigma=-M(d/2)/I$ with tension positive.

## Measured results

Interior stations below are at $x=0.1875$ m, the midpoint of the first element. Absolute errors have the units of their row. Relative error is $|u_h-u|/|u|$, evaluated against the exact rational reference before rounding. It is undefined for a zero reference.

| Load | Quantity | Analytical | FE | Absolute error | Relative error |
| --- | --- | ---: | ---: | ---: | ---: |
| Tip | Tip displacement (m) | -0.00216 | -0.002160000000000021 | 2.128e-17 | 9.851e-15 |
| Tip | Tip rotation (rad) | -0.00216 | -0.002160000000000018 | 1.824e-17 | 8.445e-15 |
| Tip | Clamp force (N) | 120 | 120.0000000000009 | 9.095e-13 | 7.579e-15 |
| Tip | Clamp moment (N·m) | 180 | 180.0000000000018 | 1.819e-12 | 1.011e-14 |
| Tip | Strain energy (J) | 0.1296 | 0.1296000000000026 | 2.630e-15 | 2.029e-14 |
| Uniform | Tip displacement (m) | 0.00162 | 0.001620000000000018 | 1.769e-17 | 1.092e-14 |
| Uniform | Tip rotation (rad) | 0.00144 | 0.001440000000000015 | 1.527e-17 | 1.060e-14 |
| Uniform | Clamp force (N) | -240 | -240.0000000000009 | 9.095e-13 | 3.790e-15 |
| Uniform | Clamp moment (N·m) | -180 | -180.0000000000016 | 1.648e-12 | 9.158e-15 |
| Uniform | Strain energy (J) | 0.07776 | 0.0777515625000033 | 8.437e-06 | 1.085e-04 |
| Combined | Tip displacement (m) | -0.00054 | -0.0005400000000000036 | 3.585e-18 | 6.638e-15 |
| Combined | Tip rotation (rad) | -0.00072 | -0.0007200000000000029 | 2.864e-18 | 3.978e-15 |
| Combined | Clamp force (N) | -120 | -119.9999999999999 | 1.421e-13 | 1.184e-15 |
| Combined | Clamp moment (N·m) | 0 | 2.984279490192421e-13 | 2.984e-13 | n/a |
| Combined | Strain energy (J) | 0.01296 | 0.01295156250000016 | 8.437e-06 | 6.510e-04 |
| Combined | Mid-element displacement (m) | -1.9775390625e-06 | -2.109375000000082e-06 | 1.318e-07 | 6.667e-02 |
| Combined | Mid-element shear (N) | 90 | 89.99999999999986 | 1.421e-13 | 1.579e-15 |
| Combined | Mid-element equilibrium moment (N·m) | -19.6875 | -19.68750000000028 | 2.771e-13 | 1.408e-14 |
| Combined | Mid-element top stress (Pa) | 1575000 | 1500000.000000022 | 7.500e+04 | 4.762e-02 |
| Combined | Max free force residual (N) | 0 | 6.821210263296962e-13 | 6.821e-13 | n/a |
| Combined | Max free moment residual (N·m) | 0 | 1.70530256582424e-13 | 1.705e-13 | n/a |

The combined loads cancel the clamp moment while leaving a nonzero tip displacement. At the interior station, equilibrium recovery reproduces the section moment to $2.77\times10^{-13}$ N·m. The curvature-based top stress is 75,000 Pa below the continuum value. Under uniform loading the exact displacement is quartic and the element field is cubic. On an element $[a,b]$, the difference is $w-w_h=q(x-a)^2(x-b)^2/(24EI)$. The tests differentiate this remainder to predict the FE slope, moment and stress, in addition to comparing with the continuum values above. For a pure tip force the remainder vanishes. The refinement test checks midpoint displacement and moment error reductions by factors of 16 and 4 when element length halves.

## Independent checks and tolerances

- **Global energy balance.** Integrating $M^2/(2EI)$ gives $U=(P^2L^3/3+PqL^4/4+q^2L^5/20)/(2EI)$ in joules. For element length $h$, the difference between the quadratic continuum moment and its linear FE projection is $(qh^2/12)(6\xi^2-6\xi+1)$ at local fraction $\xi$. Its squared integral divided by $2EI$ gives the whole-beam energy deficit $U-U_h=q^2Lh^4/(1440EI)$. Both the stored energy $d^TKd/2$ and the work $f^Td/2$ for proportionally ramped loads must match this independently predicted $U_h$. The six cases use the same coarse meshes and relative tolerance as the displacement checks, with a zero absolute floor. The table reports error against the continuum $U$.
- **Scaling.** The tip reference is $PL^3/(3EI)+qL^4/(8EI)$. Cases independently reverse and triple the loads, double $E$, double $L$ or double $d$. The force term scales with $L^3$, the uniform-load term with $L^4$, and both scale with $1/(Ed^3)$. Each modified beam is compared directly with this formula for pure and combined loads.
- **Assembly.** For each global unit displacement or slope, the operator tests fit a cubic on each element to its two endpoint values and slopes. The four end tractions from $M=EIw''$ and $V=-EIw'''$ give one column of the stiffness. Integrating this virtual displacement against $q$ and adding the tip work gives one load entry. Rational arithmetic includes shared-node additions, cancellations and structural zeros. Symmetry is checked exactly. Component comparisons use relative tolerance $8\epsilon$ and zero absolute tolerance for the few operations that round each entry.
- **Kinematics.** The homogeneous solution and both clamp DOFs must be exactly zero. The new coarse-mesh displacement and rotation checks use relative tolerance $2\times10^{-12}$ with zero absolute floor. For scale, the two-norm condition number of the diagonally normalized four-element free matrix is about 1544, giving $\kappa_2\epsilon\approx3.4\times10^{-13}$. The tolerance allows several such roundoff increments through the solve and interpolation. Here $\epsilon=2^{-52}$ for binary64.
- **Forces and stresses.** Put $S=|P|+|q|L$. The absolute budgets for equilibrium recovery are $256\epsilon S$ N and $256\epsilon SL$ N·m, allowing for subtraction of element end actions on these short meshes and preserving a meaningful check at zero resultant. Curvature-based moments also have a $2\times10^{-12}$ relative tolerance. Their absolute moment budget propagates into stress by multiplication by $|y|/I$. At the neutral axis stress must be exactly zero.
- **Residuals.** Each new free-row test applies the independently derived rational matrix and load to the exact binary values of the computed DOFs. It bounds $|(Kd-f)_i|$ by $64\epsilon(\sum_j |K_{ij}d_j|+|f_i|)$ and checks the reported residual against this recomputation. The scale has the units of its row and allows for sparse factorization and the short row sum. Reaction rows are checked against external equilibrium. The existing suite also injects an incorrect finite solution and requires the solver to reject it.

## Analytical correction

For $P=-120$ N and $q=160$ N/m, $M(0)=0$. Close to the clamp the original analytical API subtracted separately rounded point-load and uniform-load responses, losing significant digits in the leading nonzero term. At $x=2^{-28}$ m, both independent regression cases failed. The corrected expressions integrate $M(0)-V(0)x+qx^2/2$, cancelling the root moment before evaluating the smaller terms.

| Field | Rational reference, rounded | Before correction | After correction | Final absolute error | Final relative error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Displacement (m) | −1.6543612230517301e−29 | −1.6543612251060552e−29 | −1.6543612230517298e−29 | 2.799e−45 m | 1.692e−16 |
| Rotation (rad) | −1.3322676273443729e−20 | −1.3322676295501877e−20 | −1.3322676273443728e−20 | 1.111e−36 rad | 8.342e−17 |

These analytical tests use $32\epsilon$ relative tolerance and zero absolute tolerance. The polynomial requires only a few floating-point operations once the leading cancellation is resolved. A fixed absolute floor would mask complete loss of these small signals.

### Section forces near the clamp

The section equilibrium checks use $x=10^{-6}$ m with $q=160$ N/m. For $P=-240$ N the root shear vanishes, and for $P=-120$ N the root moment vanishes. Computing the outboard distance first lost precision in both cases. Near the clamp the corrected calculation combines opposing root loads before subtracting the inboard load. The tests use the same $32\epsilon$ relative budget as the analytical kinematics regressions. Each reference uses the exact binary station supplied to the API.

| Field | Analytical, rounded | Before correction | Corrected | Final absolute error | Final relative error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Shear (N) | −0.00016 | −0.00015999999999394277 | −0.00015999999999999999 | 6.776e−21 N | 4.235e−17 |
| Moment (N·m) | −0.00011999992 | −0.00011999991999545708 | −0.00011999992 | 2.874e−21 N·m | 2.395e−17 |

## Scope and reproduction

Verification covers linear static Euler–Bernoulli bending of slender prismatic rectangular cantilevers with constant $EI$, an ideal clamp, a transverse tip force and a full-span uniform load. Stress recovery represents longitudinal bending stress. Local clamp stresses, shear deformation, large rotations and material nonlinearity lie outside the model. The benchmark data are computational. Experimental validation and accuracy on arbitrarily fine or ill-conditioned meshes remain open. Small free-row residuals measure equation balance and can coexist with the interior field errors shown above.

The 126-test checkpoint used Windows, Python 3.15.2, NumPy 2.5.5, SciPy 1.18.1 and pytest 9.2.0. To print the [measured results](#measured-results), run the following from the project root with the [solver environment](../README.md#quick-start) active.

```sh
python -X utf8 -m examples.verify_cantilever
```

The uniform case here applies **+160 N/m upward**. The [dashboard benchmark](../README.md#reproduce-the-benchmark) applies **−160 N/m downward**, reversing the signs of the displacement and reactions. For the full suite and Ruff commands, see [Run the checks](../README.md#run-the-checks).
