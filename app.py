"""StructuraFEA interactive cantilever dashboard. Launch with streamlit run app.py."""

import numpy as np
import pandas as pd
import streamlit as st

from dashboard.analysis import (
    MODULI,
    analyze,
    assumption_warnings,
    make_beam,
    refinement,
)
from dashboard.charts import FIELDS, csv_bytes, curves, field_png

st.set_page_config(page_title="StructuraFEA", layout="wide")

BENCHMARK = {
    "material": "Steel",
    "custom_e": 200.0,
    "length": 1.5,
    "width": 30.0,
    "height": 50.0,
    "loading": "Uniform load",
    "force": 0.0,
    "load": -160.0,
    "count": 4,
}


def reset_benchmark() -> None:
    """Restore the four-element benchmark with a uniform downward load."""
    st.session_state.update(BENCHMARK)


def run() -> None:
    """Render inputs, solve the active case and display its response."""
    for key, value in BENCHMARK.items():
        st.session_state.setdefault(key, value)
    with st.sidebar:
        st.header("Model inputs")
        material = st.selectbox("Material", [*MODULI, "Custom"], key="material")
        if material == "Custom":
            modulus = st.number_input(
                "Young’s modulus (GPa)", 0.001, 2000.0, key="custom_e", format="%.3f"
            )
        else:
            modulus = MODULI[material]
            st.caption(f"Nominal Young’s modulus · {modulus:g} GPa")
        length = st.number_input("Span (m)", 0.01, 100.0, step=0.1, key="length")
        w, h = st.columns(2)
        width = w.number_input("Width (mm)", 0.1, 5000.0, step=1.0, key="width")
        height = h.number_input("Depth (mm)", 0.1, 5000.0, step=1.0, key="height")
        st.divider()
        mode = st.selectbox(
            "Loading", ["Uniform load", "Tip force", "Combined"], key="loading"
        )
        force = st.number_input(
            "Tip force P (N)",
            -1e7,
            1e7,
            step=10.0,
            key="force",
            disabled=mode == "Uniform load",
        )
        load = st.number_input(
            "Uniform load q (N/m)",
            -1e7,
            1e7,
            step=10.0,
            key="load",
            disabled=mode == "Tip force",
        )
        force = 0.0 if mode == "Uniform load" else force
        load = 0.0 if mode == "Tip force" else load
        st.caption("Negative loads act downward.")
        count = st.number_input("Finite elements", 1, 64, step=1, key="count")
        st.button("Reset to benchmark", on_click=reset_benchmark, width="stretch")

    st.title("StructuraFEA")
    st.caption(f"Cantilever bending  /  {material}  /  {mode}  /  {count} elements")
    try:
        beam = make_beam(length, width, height, modulus)
        result = analyze(beam, count, force, load)
    except (TypeError, ValueError, np.linalg.LinAlgError) as exc:
        st.error(f"Could not solve this model. {exc}")
        return
    for message in assumption_warnings(result):
        st.warning(message)
    fem, exact, fields = result.fem, result.exact, result.fields
    a, b, c = st.columns(3)
    a.metric(
        "Peak |displacement|",
        f"{result.max_displacement * 1e3:.5g} mm",
        border=True,
        help=f"Maximum of the cubic FE field at x = {result.displacement_station:.6g} m.",
    )
    b.metric("Tip rotation", f"{fem.rotation(length):.5g} rad", border=True)
    c.metric(
        "Peak |bending stress|",
        f"{result.max_stress / 1e6:.5g} MPa",
        border=True,
        help="Extreme-fiber stress from FE curvature, including element ends.",
    )

    page = st.radio(
        "Analysis view",
        ["Response", "Mesh convergence", "Theory & verification"],
        horizontal=True,
        label_visibility="collapsed",
    )
    if page == "Response":
        left, right = st.columns([2.3, 1])
        with left:
            st.subheader("Beam geometry")
            centerline = fields.assign(
                deformed_mm=1000 * fields.w_fem_m, undeformed_mm=0.0
            )
            st.altair_chart(
                curves(
                    centerline,
                    "x_m",
                    "Span (m)",
                    "Transverse position (mm)",
                    {"Deformed": "deformed_mm", "Undeformed": "undeformed_mm"},
                    200,
                ),
                width="stretch",
            )
            st.caption(
                "Clamp at x = 0. Vertical and horizontal axes use different scales."
            )
        with right:
            st.subheader("Section & support")
            reactions = fem.support_reactions
            properties = {
                "Second moment I": f"{beam.section.second_moment_of_area:.5g} m⁴",
                "Rigidity EI": f"{beam.flexural_rigidity:.5g} N·m²",
                "Degrees of freedom": f"{len(fem.dofs)} total · {len(fem.dofs) - 2} free",
                "Clamp force": f"{reactions.force:.6g} N",
                "Clamp moment": f"{reactions.moment:.6g} N·m",
            }
            st.table(
                pd.DataFrame(
                    properties.items(), columns=["Quantity", "Value"]
                ).set_index("Quantity")
            )
        st.divider()
        name = st.selectbox("Response distribution", list(FIELDS), key="response_field")
        ylabel, series = FIELDS[name]
        st.altair_chart(
            curves(fields, "x_m", "Span (m)", ylabel, series), width="stretch"
        )
        if name in ("Bending stress", "Bending moment", "Shear force"):
            st.caption(
                "Section equilibrium includes the outboard load. Curvature gives EI w″ and top-fiber stress −Ey w″. Bottom-fiber stress has the opposite sign."
            )
        if name == "Bending stress":
            fraction = st.slider("Stress section, x/L", 0.0, 1.0, 0.0, 0.01)
            x = length * fraction
            fibers = np.linspace(-beam.section.height / 2, beam.section.height / 2, 33)
            section = pd.DataFrame(
                {
                    "y_m": fibers,
                    "x_m": x,
                    "fem_Pa": [fem.bending_stress(x, y) for y in fibers],
                    "exact_Pa": [exact.bending_stress(x, y) for y in fibers],
                }
            )
            st.altair_chart(
                curves(
                    section,
                    "y_m",
                    "Fiber coordinate (m)",
                    "Axial stress (Pa)",
                    {"Curvature": "fem_Pa", "Analytical": "exact_Pa"},
                    200,
                ),
                width="stretch",
            )
            st.download_button(
                "Download stress section · CSV",
                csv_bytes(section),
                "stress_section.csv",
                "text/csv",
            )
        probe = length / 3
        reference = exact.displacement(probe)
        measured = fem.displacement(probe)
        error = abs(measured - reference)
        relative = (
            f"{100 * error / abs(reference):.4g}%"
            if reference
            else "undefined (zero reference)"
        )
        st.markdown(
            f"**Interior comparison at x = L/3** · FEM {measured:.8g} m · analytical {reference:.8g} m · absolute error {error:.3g} m · relative error {relative}"
        )
        dl1, dl2 = st.columns(2)
        dl1.download_button(
            "Download span fields · CSV",
            csv_bytes(fields),
            "beam_fields.csv",
            "text/csv",
        )
        dl2.download_button(
            "Download selected plot · PNG",
            field_png(fields, name),
            "beam_response.png",
            "image/png",
        )
    elif page == "Mesh convergence":
        st.subheader("Mesh refinement")
        st.caption(
            "Seven solves of the active load case. Displacement is compared at x = L/3 and curvature error is integrated over the span."
        )
        table = refinement(beam, force, load)
        measure = st.selectbox(
            "Error measure", ["Interior displacement (m)", "Energy norm (√J)"]
        )
        col = (
            "displacement_error_m"
            if measure.startswith("Interior")
            else "energy_error_sqrt_J"
        )
        st.altair_chart(
            curves(
                table,
                "elements",
                "Number of elements",
                measure,
                {"Error": col},
                log_axes=bool((table[col] > 0).all()),
            ),
            width="stretch",
        )
        if load == 0:
            st.info(
                "The pure tip-force solution is cubic. Discretization errors are zero in exact arithmetic, so the measured errors reflect roundoff. Zero loading gives zero errors."
            )
        st.dataframe(
            table,
            width="stretch",
            hide_index=True,
            column_config={
                "elements": "Elements",
                "h_m": "Element length (m)",
                "displacement_error_m": "Displacement error at L/3 (m)",
                "energy_error_sqrt_J": "Energy error (√J)",
            },
        )
        st.download_button(
            "Download mesh study · CSV",
            csv_bytes(table),
            "mesh_convergence.csv",
            "text/csv",
        )
    else:
        st.subheader("Euler–Bernoulli cantilever")
        st.latex(r"EI w''''=q,\quad I=bh^3/12,\quad w(0)=w'(0)=0")
        st.latex(r"M=EIw'',\quad V=-M',\quad M(L)=0,\quad V(L^-)=P")
        st.write(
            "Positive displacement and shear point upward. Positive slope and bending moment are counterclockwise. Longitudinal tension is positive. A cubic Hermite element carries displacement and slope at each node."
        )
        st.subheader("Verification and limitations")
        st.write(
            "In the uniform-load benchmark, mesh refinement showed fourth-order "
            "convergence of displacement at x = L/3 and second-order convergence "
            "in the energy norm. Check an interior point because even a coarse "
            "mesh can reproduce the exact tip displacement."
        )
        st.latex(r"\|e\|_E^2=\int_0^L EI\,[M/(EI)-w_h'']^2\,dx")
        st.write(
            "The model assumes a straight prismatic beam, constant linear elasticity, small rotations and an ideal clamp. The warnings screen for span/depth below 10, deflection/span above 5%, or slope above 0.1 rad. They are heuristics. Shear deformation, yielding, local clamp stresses and experimental validation are outside the model. Material presets are representative values."
        )


run()
