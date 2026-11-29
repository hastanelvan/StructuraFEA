"""Numerical and export checks for the reproducible Phase 6 benchmark."""

from math import sqrt
from pathlib import Path

import numpy as np
import pytest
from PIL import Image

from examples.mesh_convergence import convergence_study
from examples.scientific_visualization import generate_results
from examples.verify_cantilever import LENGTH, RIGIDITY, reference_at


def test_uniform_load_convergence() -> None:
    """Compare computed errors with the exact Hermite interpolation remainder."""
    rows = convergence_study()
    assert [r.elements for r in rows] == [1, 2, 4, 8, 16, 32, 64]
    exact_w = float(reference_at(LENGTH / 3, 0, -160).displacement)
    for r in rows:
        assert r.x_m == float(LENGTH / 3)
        assert r.w_exact_m == pytest.approx(exact_w, rel=8 * np.finfo(float).eps, abs=0)
        assert r.h_m == float(LENGTH / r.elements)
        assert r.w_error_m == abs(r.w_fem_m - r.w_exact_m)
        assert r.w_relative == pytest.approx(
            r.w_error_m / abs(exact_w), rel=2e-15, abs=0
        )
        # At L/3 the local fraction alternates between 1/3 and 2/3.
        reference_error = 160 * r.h_m**4 / (486 * float(RIGIDITY))
        if r.elements <= 8:
            # At N=8 the subtracted deflections are ~44000 times their difference.
            assert r.w_error_m == pytest.approx(reference_error, rel=5e-8, abs=0)
        if r.elements > 1:
            # Require fourth-order decay even on the finest mesh, where cancellation
            # and the conditioning of the linear system affect the last digits.
            assert r.w_order == pytest.approx(4.0, abs=0.15)
            assert r.energy_order == pytest.approx(2.0, abs=1e-7)
        else:
            assert r.w_order is None and r.energy_order is None
        reference_norm = 160 * r.h_m**2 * sqrt(float(LENGTH / (720 * RIGIDITY)))
        assert r.energy_error_sqrt_J == pytest.approx(reference_norm, rel=1e-8, abs=0)
        assert r.energy_relative == pytest.approx(
            1 / (6 * r.elements**2), rel=1e-8, abs=0
        )


@pytest.fixture(scope="module")
def exports(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Render a fresh set of PNG and CSV outputs using the normal entry point."""
    output = tmp_path_factory.mktemp("phase6")
    generate_results(output)
    return output


@pytest.mark.parametrize(
    "name",
    [
        "geometry",
        "displacement",
        "rotation",
        "shear",
        "moment",
        "bending_stress",
        "force_displacement",
        "mesh_convergence",
    ],
)
def test_png_export(exports: Path, name: str) -> None:
    """Decode every new image and check publication resolution and visible content."""
    with Image.open(exports / f"{name}.png") as im:
        assert im.format == "PNG"
        assert im.width >= 2000 and im.height >= 900
        assert im.info["dpi"] == pytest.approx((300, 300), abs=0.02)
        assert np.std(np.asarray(im.convert("L"))) > 5


def test_exported_fields_and_stress(exports: Path) -> None:
    """Verify physical values in the actual field CSVs at the first element midpoint."""
    data = np.genfromtxt(exports / "beam_fields.csv", delimiter=",", names=True)
    x = LENGTH / 8
    h = LENGTH / 4
    (point,) = data[data["x_m"] == float(x)]
    exact = reference_at(x, 0, -160)
    for name, value in [
        ("w_exact_m", exact.displacement),
        ("theta_exact_rad", exact.rotation),
        ("shear_exact_N", exact.shear),
        ("moment_exact_Nm", exact.moment),
        ("shear_fem_N", exact.shear),
        ("moment_equilibrium_Nm", exact.moment),
        ("w_fem_m", exact.displacement + 160 * h**4 / (384 * RIGIDITY)),
        ("theta_fem_rad", exact.rotation),
    ]:
        assert point[name] == pytest.approx(float(value), rel=2e-12, abs=0)
    moment = exact.moment - 160 * h**2 / 24
    assert point["moment_curvature_Nm"] == pytest.approx(
        float(moment), rel=2e-12, abs=0
    )
    grid = np.genfromtxt(exports / "bending_stress.csv", delimiter=",", names=True)
    section = grid[grid["x_m"] == float(x)]
    assert len(section) == 21
    for name, m in [("stress_exact_Pa", exact.moment), ("stress_fem_Pa", moment)]:
        expected = -float(m) * section["y_m"] / 3.125e-7
        np.testing.assert_allclose(section[name], expected, rtol=2e-12, atol=0)


def test_exported_compliance_and_mesh_series(exports: Path) -> None:
    """Check the signed force sweep and that the convergence CSV spans all refinements."""
    sweep = np.genfromtxt(exports / "force_displacement.csv", delimiter=",", names=True)
    np.testing.assert_array_equal(sweep["tip_force_N"], np.linspace(-120, 120, 9))
    compliance = float(LENGTH**3 / (3 * RIGIDITY))
    for name in ("w_tip_exact_m", "w_tip_fem_m"):
        np.testing.assert_allclose(
            sweep[name], sweep["tip_force_N"] * compliance, rtol=2e-12, atol=0
        )
    meshes = np.genfromtxt(exports / "mesh_convergence.csv", delimiter=",", names=True)
    np.testing.assert_array_equal(meshes["elements"], [1, 2, 4, 8, 16, 32, 64])
    np.testing.assert_allclose(
        meshes["energy_relative"], 1 / (6 * meshes["elements"] ** 2), rtol=1e-8, atol=0
    )
