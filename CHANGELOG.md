# Changelog

## Unreleased

Planned for **v1.0.1**.

### Added

- A [Python API example](README.md#python-api) that reproduces the uniform-load benchmark and prints the tip displacement and clamp reactions.
- Two regression tests covering dashboard analysis without the example scripts and the sampling grid, data types and column order of the exported beam fields.

### Changed

- The [installation guide](README.md#quick-start) separates the standalone solver (Python 3.10+) from the dashboard, visualization and full test suite (Python 3.11+). Dashboard users can install just the dashboard extra.
- The dashboard and example scripts share the mesh sizes, field sampling and energy-error calculation in an internal solver module.
- The dashboard explains mesh convergence in engineering terms and shows units in the refinement table headings.

### Fixed

- The [verification record](docs/release_audit.md#post-publication-verification) distinguishes the local v1.0.0 audit from the subsequent successful GitHub Actions runs on `main` and the `v1.0.0` tag.
- The [reproduction commands](README.md#benchmark-exports) write to `build/benchmark-results/` so routine exports preserve the committed benchmark archive.
- The [dashboard screenshots](README.md#dashboard-screenshots) show the complete bending-stress axes and all seven mesh refinement rows.

## [v1.0.0](https://github.com/hastanelvan/StructuraFEA/tree/v1.0.0)

The initial public release included the Euler–Bernoulli cantilever solver, Streamlit dashboard, analytical comparisons and mesh convergence benchmarks. The [release audit](docs/release_audit.md#compatibility-and-executed-checks) recorded 148 passing tests in the full Windows environment.
