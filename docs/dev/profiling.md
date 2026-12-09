# Profiling pyGVEC

The python layer of GVEC is instrumented with [`scope-profiler`](https://github.com/max-models/scope-profiler), a required dependency of pyGVEC.
The instrumentation consists of named *regions* placed around the hotspots of the free-boundary and minimization code.
These regions are inert (and essentially free) unless profiling is enabled, as described below.

```{note}
This is independent of the `Profile` CMake build type (see [configuring compilation options](/user/install.md#configuring-compilation-options)), which compiles the FORTRAN core with profiling support.
```

## Enabling profiling

### With `pygvec run`

When running GVEC through the [pygvec CLI](/user/pygvecCLI.md), add the `--timings` option:

```bash
pygvec run parameter.toml --timings              # writes {ProjectName}_timings.h5
pygvec run parameter.toml --timings=my_run.h5    # writes my_run.h5
```

Place `--timings` after the positional arguments (or use `--timings=FILE`), as otherwise the parameter file would be taken as FILE.
Only the GVEC run itself is profiled: reading the parameter file, writing diagnostics (`-d`) and plotting (`-p`) are not.

### With the `scope-profiler` CLI

The simplest option, which requires no changes to the script, is to run it through the `scope-profiler` CLI:

```bash
scope-profiler run my_gvec_script.py
```

Running the same script with `python my_gvec_script.py` leaves profiling disabled and creates no output file.

### With a profiling session

Alternatively, wrap the code to be profiled in a `ProfileManager.session`:

```python
from gvec.profiling import ProfileManager

with ProfileManager.session():
    ...  # e.g. gvec.run(...)
```

At the end of the run a per-region summary is printed (suppressed by `pygvec run -q`) and the profiling data is written to an HDF5 file: `{ProjectName}_timings.h5` with `pygvec run --timings`, otherwise `profiling_data.h5`.
Choose another file with `--timings=FILE`, `scope-profiler run -o ...` or `ProfileManager.session(file_path=...)`.
See the [`scope-profiler` documentation](https://max-models.github.io/scope-profiler/) for output formats, post-processing and further options.

### Fine-grained regions

Regions inside the inner loops (e.g. the BIEST call or the coil-field evaluation) carry the opt-in tag `fine_grain` (available as [`gvec.profiling.FINE_GRAIN_TAG`](#gvec.profiling.FINE_GRAIN_TAG)).
They are **not** recorded in a default profiling run, to keep its overhead and output small.
Enable them explicitly with:

```bash
pygvec run parameter.toml --timings-detail   # implies --timings
scope-profiler run --enable-tag fine_grain my_gvec_script.py  # or --enable-tag '*'
```

or, within the script:

```python
with ProfileManager.session(enable_tags=["fine_grain"]):  # or ["*"] for all opt-in tags
    ...
```

or set the environment variable `SCOPE_PROFILER_ENABLE_TAGS=fine_grain`.

## Instrumented regions

Nested regions are indented. Regions tagged `fine_grain` are only recorded when that tag is enabled.

| Region | Location | Tags |
|---|---|---|
| `run_stage` | `FixedBoundaryRun._run_stage`, `FreeBoundaryRun._run_stage` | |
| &emsp;`diag_stage_eval` | evaluation of the radial diagnostics of the stage in `FixedBoundaryRun._run_stage` | |
| &emsp;`free_boundary_loop` | loop over the free-boundary updates in `FreeBoundaryRun._run_stage` | |
| &emsp;`solve_fixed_boundary_final` | final fixed-boundary minimization in `FreeBoundaryRun._run_stage` | |
| `bind` | `State.bind` (in `gvec.core.state._binding`): initialization of the FORTRAN library for a state | `fine_grain` |
| `update_diagnostics` | `FreeBoundaryRun._update_diagnostics` | `fine_grain` |
| `get_B2_fp` | `_get_B2_fp` (in `gvec.core.run.free_boundary`) | |
| &emsp;`eval_coil_field` | coil field at the plasma boundary | `fine_grain` |
| &emsp;`call_BIEST` | plasma contribution to the external field (BIEST) | `fine_grain`, `biest` |
| `solve` | `MinimizationState.solve` | |
| `minimize` | `MinimizationState._minimize` | |
| `get_new_iota` | `MinimizationState._get_new_iota` | |
| `get_new_iota_evaluate` | `MinimizationState._get_new_iota_evaluate` | `fine_grain` |
| &emsp;`eval_aux_near_axis` | evaluation near the axis, for the on-axis extrapolation | `fine_grain` |
| &emsp;`eval_full_rho2` | evaluation on the full radial grid | `fine_grain` |
| `free_boundary_update` | `MinimizationState._free_boundary_update` | `fine_grain` |

## Adding new regions

* Import the profiling hooks from `gvec.profiling`, never from `gvec.util`: `gvec.util` must stay free of third-party imports, as it is also imported standalone (without an installed gvec) by `test-CI/conftest.py`.
* Instrument hotspot functions with the decorator `@ProfileManager.profile("name")`, and blocks inside a function with the context manager `with ProfileManager.region("name"):`.
* Name a region after the function it instruments, but **without a leading underscore**, e.g.:

  ```python
  @ProfileManager.profile("minimize")
  def _minimize(self, ...):
  ```

* Tag regions that are entered many times per run, or that resolve the inside of an already instrumented function, with `FINE_GRAIN_TAG`, so that a default profiling session stays lightweight:

  ```python
  from gvec.profiling import ProfileManager, FINE_GRAIN_TAG

  with ProfileManager.region("call_BIEST", tags=[FINE_GRAIN_TAG]):
      ...
  ```

* When combined with `@with_binding`, place `@ProfileManager.profile` *below* it, so that the region covers only the wrapped function and not the binding:

  ```python
  @with_binding
  @ProfileManager.profile("minimize")
  def _minimize(self, ...):
  ```
