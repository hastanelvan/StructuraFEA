"""Verify the dashboard data adapter, exports and Streamlit interactions."""

import subprocess
import sys
from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from PIL import Image
from streamlit.testing.v1 import AppTest

from dashboard.analysis import analyze, assumption_warnings, make_beam, refinement
from dashboard.charts import csv_bytes, field_png


def test_analysis_without_examples() -> None:
    """Use a fresh interpreter so other tests cannot preload the example scripts."""
    script = """
import sys
sys.path.insert(0, ".")
sys.modules["examples"] = None

from dashboard.analysis import analyze, make_beam, refinement

beam = make_beam(1.5, 30, 50, 200)
analyze(beam, 4, 0, -160)
refinement(beam, 0, -160)
"""
    subprocess.run(
        [sys.executable, "-I", "-c", script],
        cwd=Path(__file__).resolve().parents[1],
        check=True,
    )


def test_benchmark_metrics_and_exports() -> None:
    """Check SI conversions, signed support reactions and the FE curvature peak."""
    beam = make_beam(1.5, 30, 50, 200)
    assert beam.flexural_rigidity == pytest.approx(62500, rel=1e-14)
    assert beam.section.second_moment_of_area == pytest.approx(
        3.125e-7, rel=1e-14, abs=0
    )
    result = analyze(beam, 4, 0, -160)
    assert result.max_displacement == pytest.approx(0.00162, rel=2e-12)
    assert result.displacement_station == beam.length
    assert result.fem.rotation(1.5) == pytest.approx(-0.00144, rel=2e-12)
    assert result.fem.support_reactions.force == pytest.approx(240, rel=2e-12)
    assert result.fem.support_reactions.moment == pytest.approx(180, rel=2e-12)
    # The one-sided root curvature moment is -180 + |q| h²/12.
    assert result.max_stress == pytest.approx(
        (180 - 1.875) * 0.025 / 3.125e-7, rel=2e-12
    )
    assert len(result.fem.dofs) == 10 and not assumption_warnings(result)
    table = pd.read_csv(BytesIO(csv_bytes(result.fields)))
    pd.testing.assert_frame_equal(table, result.fields, check_dtype=False)
    with Image.open(BytesIO(field_png(result.fields, "Bending moment"))) as img:
        img.verify()
        assert img.format == "PNG" and img.width >= 2000


@pytest.mark.parametrize(
    "args", [(0, 30, 50, 200), (1, -30, 50, 200), (1, 30, 0, 200), (1, 30, 50, np.nan)]
)
def test_invalid_beam(args: tuple[float, ...]) -> None:
    """Invalid physical inputs are rejected before solving."""
    with pytest.raises(ValueError):
        make_beam(*args)


def test_opposing_loads_and_screening() -> None:
    """Zero tip displacement under combined loads still permits an interior peak."""
    beam = make_beam(1.5, 30, 50, 200)
    result = analyze(beam, 4, 90, -160)
    assert 0 < result.displacement_station < beam.length
    dense = max(abs(result.fem.displacement(x)) for x in np.linspace(0, 1.5, 2001))
    assert result.max_displacement == pytest.approx(dense, rel=1e-6, abs=0)
    assert assumption_warnings(analyze(make_beam(0.2, 30, 50, 200), 2, 0, 0))
    assert assumption_warnings(analyze(beam, 4, 1e5, 0))


def test_zero_and_loaded_refinement() -> None:
    """Unloaded errors vanish and uniform-load energy errors decay as h²."""
    beam = make_beam(1.5, 30, 50, 200)
    result = analyze(beam, 4, 0, 0)
    assert result.max_displacement == result.max_stress == result.max_rotation == 0
    for q in (0, -160):
        table = refinement(beam, 0, q)
        np.testing.assert_array_equal(table.elements, [1, 2, 4, 8, 16, 32, 64])
        expected = abs(q) * table.h_m**2 * np.sqrt(1.5 / (720 * 62500))
        np.testing.assert_allclose(
            table.energy_error_sqrt_J, expected, rtol=1e-8, atol=0
        )
        if q == 0:
            assert (table.displacement_error_m == 0).all()


def test_dashboard_interactions() -> None:
    """Drive the actual Streamlit script through load changes, navigation and reset."""
    app = AppTest.from_file(
        str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=60
    ).run()
    assert not app.exception and app.title[0].value == "StructuraFEA"
    assert app.metric[0].value == "1.62 mm"
    app.selectbox(key="material").select("Custom").run()
    app.number_input(key="custom_e").set_value(100.0).run()
    assert app.metric[0].value == "3.24 mm"
    app.selectbox(key="loading").select("Combined").run()
    app.number_input(key="force").set_value(90.0).run()
    assert not app.exception
    app.radio[0].set_value("Mesh convergence").run()
    assert not app.exception and len(app.dataframe[0].value) == 7
    app.radio[0].set_value("Theory & verification").run()
    assert not app.exception and len(app.latex) > 0
    app.button[0].click().run()
    app.radio[0].set_value("Response").run()
    assert not app.exception and app.metric[0].value == "1.62 mm"
    app.selectbox(key="response_field").select("Bending stress").run()
    app.slider[0].set_value(0.5).run()
    assert not app.exception
    app.number_input(key="load").set_value(0.0).run()
    assert not app.exception and app.metric[0].value == "0 mm"
