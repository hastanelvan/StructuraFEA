# Two-node Euler–Bernoulli cantilever

The solver models small, static, in-plane bending of a straight, slender prismatic beam with constant $EI$. Plane sections remain normal to the deflected axis. The model neglects shear deformation, axial extension, material nonlinearity, and local stresses near the clamp or load application point. The [analytical model](analytical.md) defines the same rectangular section and loading.

## Equations and signs

Let $x$ increase from the clamp to the free tip, and let $w$ and the fiber coordinate $y$ increase upward. Positive rotation $\theta=w'$ and external couples are counterclockwise. On the right cut face of the left segment, positive shear $V$ acts upward and positive bending moment $M$ acts counterclockwise. Thus $M=EIw''$, $V=-M'$ and $V'=-q$. With a uniform load $q$ (N/m) and a tip force $F$ (N), the boundary value problem is

$$
EIw^{(4)}=q,\qquad w(0)=w'(0)=0,\qquad M(L^-)=0,\qquad V(L^-)=F.
$$

Multiplying by a virtual displacement $v$ with $v(0)=v'(0)=0$ and integrating by parts twice gives

$$
\int_0^L EI\,v''w''\,dx=\int_0^L vq\,dx+v(L)F .
$$

## Interpolation and assembly

A uniform mesh with $n$ elements has $n+1$ nodes. Element $i$ connects nodes $i$ and $i+1$. The displacement (m) and rotation (rad) at node $i$ occupy global degrees of freedom $2i$ and $2i+1$. On an element of length $h$, define $\xi=(x-x_i)/h$ and $d_e=[w_i,\theta_i,w_{i+1},\theta_{i+1}]^T$. The cubic Hermite interpolant $w_h=N d_e$ uses

$$
N=[1-3\xi^2+2\xi^3,\quad h(\xi-2\xi^2+\xi^3),\quad
3\xi^2-2\xi^3,\quad h(-\xi^2+\xi^3)] .
$$

Shared displacement and slope degrees of freedom make $w_h$ and $w_h'$ continuous across nodes. With $B=d^2N/dx^2$, substitution into the weak form and exact integration give

$$
k_e=\int_e B^T EI B\,dx=\frac{EI}{h^3}
\begin{bmatrix}
12&6h&-12&6h\\
6h&4h^2&-6h&2h^2\\
-12&-6h&12&-6h\\
6h&2h^2&-6h&4h^2
\end{bmatrix},\quad
f_e=\int_e N^T q\,dx=\frac{qh}{2}
\begin{bmatrix}1\\h/6\\1\\-h/6\end{bmatrix}.
$$

The entries of $f_e$ alternate between forces (N) and couples (N·m). Assembly adds contributions at shared degrees of freedom and adds $F$ to the tip displacement row. The clamp fixes degrees of freedom 0 and 1. After extracting the free rows and columns, the solver forms a diagonal scaling $D_{ii}=1/\sqrt{(K_{ff})_{ii}}$. It solves $(D K_{ff} D)z=D f_f$ using a SciPy sparse direct solver, recovers $d_f=Dz$, and restores the two exact zeros at the clamp. Scaling gives the reduced matrix a unit diagonal and balances displacement and rotation equations numerically.

The residual $r=Kd-f$ uses the original assembled equations. Its first two entries give the external clamp force (N) and moment (N·m). Each remaining entry measures imbalance on a free degree of freedom. In addition to checking symmetry and finite values, the solver checks each free residual against $100\epsilon$ times the corresponding entry of $|K_{ff}|\,|d_f|+|f_f|$, where absolute values are entrywise and $\epsilon$ is float64 machine epsilon. A small residual measures satisfaction of the discrete equations. Very fine meshes can still lose field accuracy through ill-conditioning and cancellation in derivatives.

## Recovering fields between nodes

| Quantity | Result method | Computation and units |
| --- | --- | --- |
| Displacement | `displacement(x)` | $Nd_e$, m |
| Rotation | `rotation(x)` | $N'd_e$, rad |
| Curvature | `curvature(x)` | $Bd_e$, m⁻¹ |
| Moment from curvature | `bending_moment(x)` | $EI Bd_e$, N·m |
| Longitudinal fiber stress | `bending_stress(x, y)` | $-E y Bd_e$, Pa, tension positive |
| Shear from equilibrium | `equilibrium_shear_force(x)` | Balance of transverse loads across a cut, N |
| Moment from equilibrium | `equilibrium_bending_moment(x)` | Balance of moments about that cut, N·m |

Primes in the table denote physical $x$ derivatives. Stress sampling accepts $y$ in metres between the bottom and top fibers. Curvature and the corresponding stress are elementwise linear. The interpolation enforces continuity only through the first derivative. At interior nodes the field methods use the element to the right, and at the tip they use the last element.

For equilibrium recovery, the right-end shear $S$ and couple $C$ are the last two entries of $k_e d_e-f_e$. If the cut is a distance $a$ from the element's right end, then $V=S+qa$ and $M=C+Sa+qa^2/2$. These fields include the load between the cut and the node. This makes the recovered moment quadratic under uniform loading and enforces the free-tip tractions up to roundoff. The curvature-based moment can have a nonzero tip value on a finite mesh. The fiber stress follows from the strain of this interpolated displacement field through Hooke's law.

## Comparison with the analytical solution

The exact tip-force response is cubic and can be represented by a single Hermite element. Under uniform loading the exact displacement is quartic. For constant $EI$ with exact integration, interpolating its exact endpoint values and slopes gives the discrete solution. To see this, integrate the interpolation error's second derivative against any linear test curvature on an element. Two integrations by parts leave only endpoint errors in displacement and slope, all zero. Consequently the nodal solution can be exact up to roundoff even when the interior displacement and curvature have discretization error.

For an element spanning $[x_i,x_{i+1}]$ the error is

$$
w-w_h=\frac{q}{24EI}(x-x_i)^2(x-x_{i+1})^2 .
$$

Halving $h$ decreases the midpoint displacement error by a factor of 16 and the midpoint curvature error by a factor of 4. The integration tests check both ratios as well as signed responses under point, uniform, combined and zero loads.

Run this example from the repository root with the project interpreter. Coordinates and displacement are in metres, moments in N·m.

```python
from structura_fea import (
    BeamGeometry,
    CantileverSolution,
    Material,
    RectangularSection,
    solve_cantilever,
)

beam = BeamGeometry(1.0, Material(200e9), RectangularSection(0.03, 0.05))
fem = solve_cantilever(beam, n_elements=4, distributed_load=1000.0)
exact = CantileverSolution(beam, distributed_load=1000.0)
for x in (0.0, 0.125, 1.0):
    print(
        x,
        fem.displacement(x),
        exact.displacement(x),
        fem.bending_moment(x),
        fem.equilibrium_bending_moment(x),
        exact.bending_moment(x),
    )
```

The four-element run gave the following rounded values. The location at 0.125 m is the midpoint of the first element.

| $x$ (m) | FE $w$ (m) | Analytical $w$ (m) | Curvature moment (N·m) | Equilibrium moment (N·m) | Analytical moment (N·m) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | 494.79167 | 500.00000 | 500.00000 |
| 0.125 | 0.00005729167 | 0.00005745443 | 385.41667 | 382.81250 | 382.81250 |
| 1 | 0.00200000 | 0.00200000 | −5.20833 | 0.00000 | 0.00000 |
