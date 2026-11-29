"""Generate the Phase 6 PNG and CSV files with python -m examples.scientific_visualization."""

import argparse
import csv
from dataclasses import asdict
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from numpy.typing import NDArray

from examples.mesh_convergence import UNIFORM_LOAD, ConvergencePoint, convergence_study
from examples.verify_cantilever import benchmark_beam
from structura_fea import CantileverSolution, FEMSolution, solve_cantilever

Columns = dict[str, NDArray[np.float64]]
INK, BLUE, ORANGE = "#233746", "#126b83", "#b04b20"
FIELD_ELEMENTS = 4
DPI = 300


def write_columns(path: Path, data: Columns) -> None:
    """Export equally sized numeric columns with SI units encoded in the headers."""
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(data)
        writer.writerows(zip(*data.values(), strict=True))


def sample_fields(fem: FEMSolution, exact: CantileverSolution) -> Columns:
    """Sample 129 equally spaced span stations, including the clamp and tip."""
    x = np.linspace(0.0, fem.beam.length, 129)
    fields = {
        "w_fem_m": fem.displacement,
        "w_exact_m": exact.displacement,
        "theta_fem_rad": fem.rotation,
        "theta_exact_rad": exact.rotation,
        "shear_fem_N": fem.equilibrium_shear_force,
        "shear_exact_N": exact.shear_force,
        "moment_equilibrium_Nm": fem.equilibrium_bending_moment,
        "moment_curvature_Nm": fem.bending_moment,
        "moment_exact_Nm": exact.bending_moment,
    }
    return {
        "x_m": x,
        **{key: np.array([field(s) for s in x]) for key, field in fields.items()},
    }


def comparison(
    ax: Axes, x: NDArray, exact: NDArray, fem: NDArray, fem_label: str = "FEM"
) -> None:
    """Distinguish coincident curves by a continuous reference and open FE markers."""
    ax.plot(x, exact, color=INK, lw=1.7, label="Analytical")
    ax.plot(
        x,
        fem,
        color=ORANGE,
        ls="--",
        lw=1.1,
        marker="o",
        mfc="white",
        ms=4,
        markevery=max(1, len(x) // 11),
        label=fem_label,
    )


def field_figures(out: Path, fields: Columns, fem: FEMSolution) -> None:
    """Export the geometry, displacement, rotation, shear and moment diagrams."""
    x = fields["x_m"]
    fig = Figure(figsize=(8, 3.0), layout="constrained")
    ax = fig.subplots()
    scale = 100
    ax.plot(x, np.zeros_like(x), "--", color=INK, label="Undeformed")
    ax.plot(x, scale * fields["w_fem_m"], color=BLUE, lw=2.4, label="Deformed (FEM)")
    ax.scatter(
        fem.mesh.nodes, scale * fem.dofs[::2], color=BLUE, zorder=3, label="Nodes"
    )
    ax.plot([0, 0], [-0.045, 0.045], color=INK, lw=4)
    ax.set(
        title="Cantilever centerline under uniform load",
        xlabel="Span, x (m)",
        ylabel="Displayed elevation (m)",
        ylim=(-0.21, 0.075),
        aspect="equal",
    )
    ax.text(
        0.98,
        0.94,
        "Vertical displacement ×100",
        transform=ax.transAxes,
        ha="right",
        va="top",
        color=INK,
    )
    ax.legend(loc="lower left")
    fig.savefig(out / "geometry.png", dpi=DPI)

    for name, title, unit, measured, reference in [
        ("displacement", "Transverse displacement", "m", "w_fem_m", "w_exact_m"),
        ("rotation", "Section rotation", "rad", "theta_fem_rad", "theta_exact_rad"),
    ]:
        fig = Figure(figsize=(7.2, 5.2), layout="constrained")
        main, error = fig.subplots(2, sharex=True, height_ratios=[2.3, 1])
        comparison(main, x, fields[reference], fields[measured])
        main.set(title=title, ylabel=f"{title} ({unit})")
        main.legend()
        error.axhline(0, color=INK, lw=0.8)
        error.plot(x, fields[measured] - fields[reference], color=BLUE)
        error.set(xlabel="Span, x (m)", ylabel=f"FEM − exact ({unit})")
        fig.savefig(out / f"{name}.png", dpi=DPI)

    for name, title, unit, measured, reference in [
        ("shear", "Shear force", "N", "shear_fem_N", "shear_exact_N"),
        ("moment", "Bending moment", "N·m", "moment_equilibrium_Nm", "moment_exact_Nm"),
    ]:
        fig = Figure(figsize=(7.2, 4.1), layout="constrained")
        ax = fig.subplots()
        ax.fill_between(x, 0, fields[reference], color=BLUE, alpha=0.08)
        comparison(ax, x, fields[reference], fields[measured], "FEM · equilibrium")
        if name == "moment":
            ax.plot(
                x,
                fields["moment_curvature_Nm"],
                color=BLUE,
                ls=":",
                lw=2.1,
                label="FEM · curvature",
            )
        ax.set(
            title=title + " under uniform load",
            xlabel="Span, x (m)",
            ylabel=f"{title} ({unit})",
        )
        ax.legend()
        fig.savefig(out / f"{name}.png", dpi=DPI)


def stress_distribution(
    out: Path, fem: FEMSolution, exact: CantileverSolution, x: NDArray
) -> None:
    """Export axial bending stress (Pa) on the span/depth grid and plot it in MPa."""
    depth = fem.beam.section.height
    y = np.linspace(-depth / 2, depth / 2, 21)
    xx, yy = np.meshgrid(x, y)
    data = {"x_m": xx.ravel(), "y_m": yy.ravel()}
    fig = Figure(figsize=(7.4, 5.0), layout="constrained")
    axes = fig.subplots(2, sharex=True, sharey=True)
    limit = exact.maximum_bending_stress / 1e6
    for ax, label, field, key in zip(
        axes,
        ["Analytical", "FEM · curvature"],
        [exact.bending_stress, fem.bending_stress],
        ["stress_exact_Pa", "stress_fem_Pa"],
    ):
        stress = np.array([[field(s, fiber) for s in x] for fiber in y])
        data[key] = stress.ravel()
        # Both fields use one signed color scale. Positive axial stress is tension.
        im = ax.pcolormesh(
            x,
            y * 1000,
            stress / 1e6,
            shading="gouraud",
            cmap="RdBu_r",
            vmin=-limit,
            vmax=limit,
        )
        ax.set(title=label, ylabel="Fiber, y (mm)")
    axes[-1].set_xlabel("Span, x (m)")
    fig.colorbar(im, ax=axes, label="Axial bending stress (MPa)")
    fig.suptitle("Bending stress through the section", fontweight="bold")
    fig.savefig(out / "bending_stress.png", dpi=DPI)
    write_columns(out / "bending_stress.csv", data)


def force_displacement(out: Path) -> None:
    """Run separate signed tip-force cases at q=0 and export their response."""
    beam = benchmark_beam()
    forces = np.linspace(-120, 120, 9)
    numerical = np.array(
        [
            solve_cantilever(beam, FIELD_ELEMENTS, tip_load=p).displacement(beam.length)
            for p in forces
        ]
    )
    analytical = np.array(
        [CantileverSolution(beam, tip_load=p).displacement(beam.length) for p in forces]
    )
    write_columns(
        out / "force_displacement.csv",
        {"tip_force_N": forces, "w_tip_fem_m": numerical, "w_tip_exact_m": analytical},
    )
    fig = Figure(figsize=(7.2, 4.1), layout="constrained")
    ax = fig.subplots()
    comparison(ax, forces, analytical, numerical)
    ax.set(
        title="Tip compliance under a point force",
        xlabel="Applied tip force (N)",
        ylabel="Tip displacement (m)",
    )
    ax.legend()
    fig.savefig(out / "force_displacement.png", dpi=DPI)


def export_convergence(out: Path, rows: list[ConvergencePoint]) -> None:
    """Export measured norms, point errors and observed orders for each mesh."""
    with (out / "mesh_convergence.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=asdict(rows[0]))
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)
    fig = Figure(figsize=(7.2, 4.6), layout="constrained")
    ax = fig.subplots()
    n = np.array([row.elements for row in rows])
    for values, order, label, marker, color in [
        ([row.w_relative for row in rows], 4, "Displacement at L/3", "o", BLUE),
        ([row.energy_relative for row in rows], 2, "Energy norm", "s", ORANGE),
    ]:
        ax.loglog(
            n,
            values[0] / n**order,
            "--",
            color=color,
            lw=1.3,
            label=f"Order {order} guide",
        )
        ax.loglog(
            n,
            values,
            ls="none",
            marker=marker,
            color=color,
            mfc="white",
            ms=6.5,
            mew=1.6,
            label=label,
        )
    ax.set_xticks(n, labels=[str(i) for i in n])
    ax.minorticks_off()
    ax.set(
        title="Mesh convergence under uniform load",
        xlabel="Number of elements",
        ylabel="Relative error (dimensionless)",
    )
    ax.legend()
    fig.savefig(out / "mesh_convergence.png", dpi=DPI)


def generate_results(out: Path) -> None:
    """Generate all figures at 300 dpi and their CSV source data in the given directory."""
    out.mkdir(parents=True, exist_ok=True)
    beam = benchmark_beam()
    fem = solve_cantilever(beam, FIELD_ELEMENTS, distributed_load=UNIFORM_LOAD)
    exact = CantileverSolution(beam, distributed_load=UNIFORM_LOAD)
    fields = sample_fields(fem, exact)
    write_columns(out / "beam_fields.csv", fields)
    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.labelcolor": INK,
            "axes.titlecolor": INK,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": "#dce3e7",
            "grid.linewidth": 0.55,
            "legend.frameon": False,
            "axes.formatter.use_mathtext": True,
        }
    ):
        field_figures(out, fields, fem)
        stress_distribution(out, fem, exact, fields["x_m"])
        force_displacement(out)
        export_convergence(out, convergence_study())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/phase6"))
    generate_results(parser.parse_args().output)
