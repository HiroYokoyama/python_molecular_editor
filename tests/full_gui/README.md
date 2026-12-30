# Full-GUI tests

`tests/gui` and `tests/e2e` run the real `MainWindow` with VTK and PyVista
**mocked**. This tier mocks none of it:

| | `tests/gui`, `tests/e2e` | `tests/full_gui` |
|---|---|---|
| Qt platform | `offscreen` | native (`windows` / `cocoa` / `xcb` under xvfb) |
| 3D widget | dummy `QWidget` | real `CustomQtInteractor` (`pyvistaqt` + VTK) |
| Window | constructed only | `show()`-n and waited on with `waitExposed` |
| 2D→3D conversion | monkeypatched to run synchronously | real `CalculationWorker` on its own `QThread` |
| Plugins | dummy manager | real manager, started in safe mode |

What it covers: the application launches, benzene is drawn through the actual
toolbar/mouse path, and the 2D→3D conversion produces chemically correct
geometry that reaches the real renderer.

`test_checklist_2d.py`, `test_checklist_3d.py` and `test_checklist_files.py`
work through [`tests/MANUAL_CHECKLIST.md`](../MANUAL_CHECKLIST.md): the items
marked **[auto]** there. They use the `gui` fixture, a `GuiDriver`
(`gui_driver.py`) that clicks, drags, opens menu entries and presses the buttons
of dialogs.

Some things it replaces, so they still need a person: the pointer position and
the held buttons (Qt reads them from the system), the system clipboard, the
native file, color and message dialogs, and the delivery of shortcuts, which
needs a window manager. A shortcut is checked on its menu entry instead. In the
3D edit dialogs, atoms are handed to the dialog rather than clicked; the clicks
themselves are covered by the measurement and atom drag tests.

## Running it

```bash
# Linux (no monitor): xvfb supplies a real X display, mesa supplies software GL
xvfb-run -a --server-args="-screen 0 1600x1200x24" \
  python -m pytest tests/full_gui -c tests/full_gui/pytest.ini -v

# Windows / macOS, on a machine with a desktop
python -m pytest tests/full_gui -c tests/full_gui/pytest.ini -v

# through the standard runner (never part of a no-flag "run everything")
python tests/run_all_tests.py --full-gui --no-cov --no-report
```

Do **not** export `QT_QPA_PLATFORM=offscreen` for this tier. `conftest.py`
unsets it anyway: with the offscreen plugin the embedded
`QVTKRenderWindowInteractor` has no native window handle, and
`ui_manager._setup_3d_picker`'s `interactor.Initialize()` then crashes the
process with an access violation instead of raising.

## No render context?

A session-scoped probe launches a throwaway subprocess that puts a VTK sphere
in a Qt window. If that subprocess dies — no display, no usable OpenGL — the
whole tier **skips** with the reason attached, because a missing GPU is an
environment fact, not a defect in the application.

Set `MOLEDITPY_FULL_GUI_REQUIRED=1` to turn that skip into a failure. CI's
Linux rendering jobs and Linux/macOS launch-probe jobs set it, so a broken runner image is reported instead of quietly
disabling every test in this directory.

## Environment variables

| Variable | Default | Effect |
|---|---|---|
| `MOLEDITPY_FULL_GUI_REQUIRED` | unset | `1` = no render context is a failure, not a skip |
| `MOLEDITPY_LAUNCH_TIMEOUT` | `180` | seconds the subprocess launch test waits before killing the app and failing |

`MOLEDITPY_LAUNCH_TIMEOUT` exists because the failure mode worth catching is a
launch that *never finishes* — reported on macOS with the PySide6 range pinned
for Python 3.9. In-process that is undetectable: an event loop that never
returns cannot be interrupted, and pytest-timeout's `signal` handler fires
inside a Qt event handler where pyvistaqt catches it. A child process can be
killed, so the hang becomes a red test instead of a stalled job.

`test_entry_point_boots_in_a_subprocess` runs `moleditpy.main.main()` itself
with `sys.argv = ["moleditpy", "--safe"]`, so `setup_logging`, the excepthook,
argparse, `qInstallMessageHandler` and the win32 AppUserModelID call are all
on the tested path — `MainWindow` is subclassed only to emit stage markers.
It polls until the window is genuinely exposed and a `plotter.render()` round
trip succeeds, then prints its verdict from inside the live loop. The stage
markers (`STAGE_QT_IMPORTED`, `STAGE_APP_IMPORTED`,
`STAGE_WINDOW_CONSTRUCTED`, `STAGE_SHOW_CALLED`,
`STAGE_EVENT_LOOP_ENTERED`) mean a timeout reports the last stage reached
rather than just "it hung".
