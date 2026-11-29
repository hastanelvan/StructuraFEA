"""Interactive field charts and high-resolution downloads from the same SI data."""

from io import BytesIO

import altair as alt
import pandas as pd
from matplotlib.figure import Figure

COLORS = ["#61ddd0", "#ffbd78", "#85aaff"]
FIELDS = {
    "Displacement": ("Displacement (m)", {"FEM": "w_fem_m", "Analytical": "w_exact_m"}),
    "Rotation": (
        "Rotation (rad)",
        {"FEM": "theta_fem_rad", "Analytical": "theta_exact_rad"},
    ),
    "Shear force": (
        "Shear (N)",
        {"Equilibrium": "shear_fem_N", "Analytical": "shear_exact_N"},
    ),
    "Bending moment": (
        "Moment (N·m)",
        {
            "Equilibrium": "moment_equilibrium_Nm",
            "Curvature": "moment_curvature_Nm",
            "Analytical": "moment_exact_Nm",
        },
    ),
    "Bending stress": (
        "Top-fiber stress (Pa)",
        {"Curvature": "stress_top_fem_Pa", "Analytical": "stress_top_exact_Pa"},
    ),
    "Displacement error": ("FEM − analytical (m)", {"Error": "w_error_m"}),
}


def curves(
    data: pd.DataFrame,
    x: str,
    xlabel: str,
    ylabel: str,
    series: dict[str, str],
    height: int = 270,
    log_axes: bool = False,
) -> alt.Chart:
    """Create a zoomable chart with physical coordinate and value tooltips."""
    frame = data[[x, *series.values()]].rename(
        columns={v: k for k, v in series.items()}
    )
    long = frame.melt(id_vars=x, var_name="Series", value_name="value")
    labels = list(series)
    return (
        alt.Chart(long)
        .mark_line(strokeWidth=2.5, point=len(data) <= 10)
        .encode(
            x=alt.X(
                f"{x}:Q",
                title=xlabel,
                scale=alt.Scale(type="log" if log_axes else "linear"),
            ),
            y=alt.Y(
                "value:Q",
                title=ylabel,
                scale=alt.Scale(zero=False, type="log" if log_axes else "linear"),
            ),
            color=alt.Color(
                "Series:N",
                scale=alt.Scale(domain=labels, range=COLORS[: len(labels)]),
                legend=alt.Legend(title=None, orient="top"),
            ),
            strokeDash=alt.StrokeDash(
                "Series:N",
                scale=alt.Scale(
                    domain=labels, range=[[1, 0], [7, 4], [2, 3]][: len(labels)]
                ),
                legend=None,
            ),
            tooltip=[
                alt.Tooltip(x, type="quantitative", title=xlabel, format=".6g"),
                "Series:N",
                alt.Tooltip("value:Q", title=ylabel, format=".8g"),
            ],
        )
        .properties(height=height)
        .interactive()
    )


def field_png(frame: pd.DataFrame, name: str) -> bytes:
    """Render the selected field and its references to an in-memory 300 dpi PNG."""
    ylabel, series = FIELDS[name]
    fig = Figure(figsize=(7.2, 4.2), layout="constrained")
    ax = fig.subplots()
    for (label, column), style in zip(series.items(), ["-", "--", ":"]):
        ax.plot(frame.x_m, frame[column], style, label=label)
    ax.set(xlabel="Span (m)", ylabel=ylabel, title=name)
    ax.grid(alpha=0.2)
    ax.legend()
    stream = BytesIO()
    fig.savefig(stream, format="png", dpi=300)
    return stream.getvalue()


def csv_bytes(data: pd.DataFrame) -> bytes:
    """Encode column names with SI units and full precision numeric data as UTF-8."""
    return data.to_csv(index=False).encode("utf-8")
