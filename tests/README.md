# MoleditPy Test Suite

This directory contains the testing infrastructure for MoleditPy.

## Quick Start: Prerequisites

Before running the tests, ensure you have the required `pytest` plugins installed:

```bash
pip install pytest pytest-qt pytest-cov pytest-timeout
```

## Quick Start: Running Tests

The recommended way to run tests is using the **Unified Runner**, which handles environment setup and executes suites in the correct order (Unit -> Integration -> E2E -> GUI).

```bash
# Run all default suites (Unit + Integration + E2E + GUI)
python tests/run_all_tests.py

# Run all tests in HEADLESS mode (recommended for CI or background runs/wsl)
python tests/run_all_tests.py --headless

# Run specific suites
python tests/run_all_tests.py --unit
python tests/run_all_tests.py --integration
python tests/run_all_tests.py --e2e
python tests/run_all_tests.py --gui --headless

# Full-GUI tier: real window and real VTK, so it needs a display.
# Never included in a no-flag run; on Linux wrap it in xvfb-run.
python tests/run_all_tests.py --full-gui --no-cov --no-report

# Pass custom arguments to pytest (e.g., run tests matching a pattern)
python tests/run_all_tests.py --unit -- -k test_edit

# Skip coverage collection (useful for CI or speed)
python tests/run_all_tests.py --no-cov

# Skip the reporting phase (Markdown/Catalog generation)
python tests/run_all_tests.py --no-report

# Exit instantly on the first error or failure (fail-fast, run each suite at most once, no retries)
python tests/run_all_tests.py -x

# Reporting and maintenance
python tests/run_all_tests.py --report-only    # Regenerate all reports without running tests
python tests/run_all_tests.py --catalog-only   # Update only the assertion catalog
```

## Mocking Architecture

To maintain high performance and prevent crashes in headless environments, we use a multi-layered mocking strategy:

### 1. Global "Sledgehammer Mock" (`tests/conftest.py`)
Applied at the very start of the `pytest` lifecycle. It pre-fills `sys.modules` with mock objects for heavy C++ extensions like **VTK** and **PyVista**. This prevents the real libraries from ever loading in test environments, eliminating GPU-related segmentation faults in CI.

### 2. Standardized App Teardown
Unit and integration tests inherit the session-scoped `app(qapp)` fixture from
`tests/conftest.py`. It deletes native widgets and delivers deferred-delete
events while pytest-qt still retains the application. E2E, GUI, and Full-GUI
keep their own `app` fixtures for their different window and rendering lifecycles.

### 3. Local Fixture Mocks
Specific directories (like `tests/gui/`) provide further mocks for UI elements, such as replacing the 3D viewport with a dummy widget and auto-answering dialogs.

`tests/rendering_stubs.py` holds the identical orientation-widget and PolyData
stand-ins used by the root and integration fixtures. Picker, plotter, and
interactor implementations stay local because their behavior differs by tier.

## Maintaining Tests Without Losing Coverage

Keep existing test cases, parametrized inputs, assertions, and skip conditions
when cleaning up fixtures or helpers. Prefer small changes to shared setup over
merging files that use different mocking strategies.

Run the same suites with coverage before and after a cleanup, using the same
Python environment and options. Save the baseline `.coverage` file before the
next unified run, which clears it. Compare collected test IDs and per-file
executed lines as well as the overall percentage; an unchanged percentage can
hide lost coverage in one module. Investigate any new skips or missing lines.

The default run covers Unit, Integration, E2E, and GUI. The Full-GUI tier still
requires a separate run with a display and OpenGL context when its fixtures or
tests change.

## Test Architecture

The MoleditPy test suite is organized into five layers, from most isolated to
least:

### 1. Unit Tests (`tests/unit/`)
**Scope:** Core scientific logic, data structures, and parsers.
*   Fast, isolated tests mocking all external dependencies.
*   Grouped into component directories; the unified runner discovers them recursively.
*   [**Read More**](unit/README.md)

### 2. Integration Tests (`tests/integration/`)
**Scope:** Real scientific calculations and component interactions.
*   Validates `CalculationWorker` pipelines and physics-based geometry (bond lengths/angles) using RDKit.
*   [**Read More**](integration/README.md)

### 3. E2E Tests (`tests/e2e/`)
**Scope:** Whole-document workflows against a real `MainWindow`.
*   Draws, converts, saves and reloads with VTK/PyVista mocked and the conversion run synchronously.
*   [**Read More**](e2e/README.md)

### 4. GUI Tests (`tests/gui/`)
**Scope:** Full application workflows and user interactions.
*   Simulates clicks, key presses, and complex workflows (e.g., drawing, undo/redo, saving) in the actual `MainWindow`.
*   [**Read More**](gui/README.md)

### 5. Full-GUI Tests (`tests/full_gui/`)
**Scope:** The one tier that mocks nothing.
*   Real `MainWindow`, shown; real PyVista/VTK widget embedded; real `CalculationWorker` thread. Draws benzene, converts it to 3D, checks the geometry, and round-trips the session through `.pmeprj`.
*   **Not** part of a no-flag `run_all_tests.py` run — it needs a display and an OpenGL context. Opt in with `--full-gui`, and on Linux run it under `xvfb-run`.
*   **CI coverage:**
    *   Full rendering suites run on Linux (Python 3.11, 3.13, 3.15) via `xvfb-run` + llvmpipe and Windows (Python 3.13). Linux requires a render context; Windows may skip if OpenGL is unavailable.
    *   Launch probe (`test_full_launch.py`) runs on **Linux, macOS and Windows** across **Python 3.9 – 3.15**. Linux and macOS require a passing probe; macOS runs the subprocess-isolated test alone. Windows may skip when OpenGL is unavailable.
*   [**Read More**](full_gui/README.md)

## Test Reports & Catalogs

To simplify human review of the test suite, the following generated reports are available:

Both of the following are written by a full `run_all_tests.py` run and are **not committed** — generate them locally when you want them:

*   **Assertion Catalog** (`assertion_catalog.md`): A comprehensive list of test assertions, mapping test names and descriptions to their core verification logic.
*   **Coverage Report** (`coverage_report.md`): A Markdown-formatted summary of the combined coverage (Unit + Integration + E2E + GUI) across the entire codebase. Per-commit coverage, with history and per-PR diffs, is on [Codecov](https://codecov.io/gh/HiroYokoyama/python_molecular_editor).

### Running Coverage Locally

You can regenerate the coverage report at any time using the provided utility:

```powershell
# From the project root
python tests/utils/print_cov.py
```
