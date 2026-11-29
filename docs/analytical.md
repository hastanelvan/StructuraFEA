# Analytical cantilever model

A beam of length $L$ is clamped at $x=0$ and free at $x=L$. The two independent loads are a transverse force $F$ at the tip (N) and a uniform transverse force per unit length $q$ over the entire span (N/m). Set either load to zero to recover the other case. Linear static equilibrium and linear elastic curvature allow the two responses to be added for loads of either sign.

## Coordinates and signs

| Quantity | Positive direction or meaning | SI unit |
| --- | --- | --- |
| $x$ | From clamp to tip | m |
| $y$, $w(x)$ | Upward, with $y=0$ at the centroidal neutral axis | m |
| $\theta(x)=w'(x)$ | Counterclockwise rotation in the $x,y$ plane | rad |
| $F$, $q$, support force $R_y$ | Upward | N, N/m, N respectively |
| Support moment $C$ | Counterclockwise couple exerted by the clamp on the beam | N·m |
| Internal shear $V(x)$ | Upward force on the right-hand cut face of the segment attached to the clamp | N |
| Internal moment $M(x)$ | Counterclockwise couple on that same cut face, giving positive curvature | N·m |
| Axial bending stress $\sigma_x(x,y)$ | Tension | Pa |

At the tip the returned section forces are the limits from inside the beam. In particular, a tip force contributes $V(L^-)=F$ even though its bending moment there is zero.

## Section properties and curvature

The rectangular cross section has width $b$ out of the bending plane and height $h$ in the $y$ direction. With homogeneous Young's modulus $E$ (Pa), the neutral axis passes through the centroid. Integrating strips of area $b\,dy$ gives the area (m²) and second moment of area (m⁴) about that axis,

$$
A=bh, \qquad I=\int_{-h/2}^{h/2}y^2 b\,dy=\frac{bh^3}{12}.
$$

Read $A$ from `section.area`, $I$ from `section.second_moment_of_area`, and $EI$ (N·m²) from `beam.flexural_rigidity`. Under small rotations, the curvature is $w''(x)$ and the axial strain at height $y$ is $-y w''(x)$. Multiplying by $E$ and taking the moment of the stresses over the section gives

$$
M(x)=EI w''(x), \qquad \sigma_x(x,y)=-\frac{M(x)y}{I}.
$$

Stress is zero at the neutral axis. Its largest magnitude at a given section is $|M(x)|h/(2I)$ at the top and bottom fibers. The model assumes a straight, slender, prismatic beam, linear elasticity, plane sections normal to the deflected axis, and small displacements and rotations. Shear deformation, local stresses at the load and support, and yielding are outside this model.

## Equilibrium and deflection

Let $a=L-x$ denote the span beyond a cut. On this span the uniform load has resultant $qa$ acting at distance $a/2$ from the cut. Balancing transverse forces and moments gives

$$
V(x)=F+qa, \qquad M(x)=Fa+\frac{qa^2}{2}.
$$

Thus $V'=-q$ and $M'=-V$, and the governing equation on the open span is $EI w^{(4)}=q$. The free-end conditions are $M(L^-)=0$ and $V(L^-)=F$. Equilibrium of the entire beam gives the two support reactions,

$$
R_y=-(F+qL), \qquad C=-\left(FL+\frac{qL^2}{2}\right).
$$

The property `maximum_bending_stress` returns the largest absolute bending stress (Pa) anywhere in the beam. It uses the extreme fibers and the largest moment magnitude along the span. For opposing loads, an interior peak can occur where $V=0$. When $q\ne 0$, compare the moment magnitudes at the endpoints and at $x=L+F/q$ if that point lies inside the span.

Integrating $w''=M/(EI)$ from the clamp and using $\theta(0)=w(0)=0$ yields the rotation and displacement,

$$
\theta(x)=\frac{F x(2L-x)}{2EI}
+\frac{q x(3L^2-3Lx+x^2)}{6EI},
$$

$$
w(x)=\frac{F x^2(3L-x)}{6EI}
+\frac{q x^2(6L^2-4Lx+x^2)}{24EI}.
$$

Setting $x=L$ gives $w(L)=FL^3/(3EI)+qL^4/(8EI)$. The University of Illinois tabulates both elastic curves and tip rotations on page 3 of its equation sheet. Its downward load magnitudes correspond to negative $F$ and $q$ here. [TAM 251 equation sheet](https://mechref.engr.illinois.edu/sol/FormulaSheet.pdf)

## Reference benchmarks

Use $L=1$ m, $b=0.03$ m, $h=0.05$ m, and $E=200\times10^9$ Pa. For each separate case below, the moment magnitude increases from tip to clamp, so either outer fiber at the clamp gives the maximum stress magnitude. With upward loading, the top fiber is in compression.

| Applied load | Expected tip displacement (m) | Expected maximum stress magnitude (Pa) |
| --- | ---: | ---: |
| $F=1000$ N, $q=0$ | 0.005333333333 | 80,000,000 |
| $F=0$, $q=1000$ N/m | 0.002 | 40,000,000 |

Run these cases through the public API from the repository root.

```python
from structura_fea import BeamGeometry, CantileverSolution, Material, RectangularSection

section = RectangularSection(width=0.03, height=0.05)
beam = BeamGeometry(length=1.0, material=Material(young_modulus=200e9), section=section)
for case in (
    CantileverSolution(beam, tip_load=1000.0),
    CantileverSolution(beam, distributed_load=1000.0),
):
    tip_displacement = case.displacement(beam.length)
    top_stress = case.bending_stress(x=0.0, y=section.height / 2)
    print(f"Tip displacement {tip_displacement:.12g} m, top stress {top_stress:.6g} Pa")
```

Supply both keywords to `CantileverSolution` for combined loading. Query `rotation(x)`, `shear_force(x)`, and `bending_moment(x)` at any scalar position from zero through $L$. Use `support_reactions.force` and `support_reactions.moment` for the clamp loads. Geometry and modulus must be positive and finite. Loads and coordinates must be finite, with stress sampling restricted to $-h/2\le y\le h/2$.
