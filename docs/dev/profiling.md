# Profiling pyGVEC

The python layer of GVEC is instrumented with [`scope-profiler`](https://github.com/max-models/scope-profiler), a required dependency of pyGVEC.
The instrumentation consists of named *regions* placed around the hotspots of the fixed- and free-boundary runs and of the energy minimization.
These regions are inert (and essentially free) unless profiling is enabled, as described below.

```{note}
This is independent of the `Profile` CMake build type (see [configuring compilation options](/user/install.md#configuring-compilation-options)), which compiles the FORTRAN core with profiling support.
```

## Enabling profiling

### With `pygvec run`

When running GVEC through the [pygvec CLI](/user/pygvecCLI.md), add the `-t`/`--timings` option:

```bash
pygvec run parameter.toml -t    # writes {ProjectName}_timings.h5
pygvec run parameter.toml -tt   # also records the fine-grained regions
```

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
ProfileManager.reset()
```

```{note}
A finished session leaves `scope-profiler` active: the instrumented regions keep recording, at full cost, for the rest of the python process, e.g. in a notebook or in a script with several runs.
Call `ProfileManager.reset()` after the session to switch profiling off again.
`pygvec run -t` does this automatically.
```

### Output

At the end of the profiled run, a per-region summary is printed (suppressed by `pygvec run -q`) and the profiling data is written to an HDF5 file: `{ProjectName}_timings.h5` with `pygvec run -t`, `profiling_data.h5` otherwise.
Choose another file with `scope-profiler run -o ...` or `ProfileManager.session(file_path=...)`.
Print the summary again with `scope-profiler inspect FILE`, including the explanatory notes that `pygvec run -t` omits.
See the [`scope-profiler` documentation](https://max-models.github.io/scope-profiler/) for output formats, post-processing and further options.

### Fine-grained regions

Regions inside the inner loops (e.g. the BIEST call or the coil-field evaluation) carry the opt-in tag `fine_grain` (available as [`gvec.profiling.FINE_GRAIN_TAG`](#gvec.profiling.FINE_GRAIN_TAG)).
They are **not** recorded in a default profiling run, to keep its overhead and output small.
For example, the time per free-boundary update or per BIEST call is only measured with them enabled.
Enable them explicitly with:

```bash
pygvec run parameter.toml -tt   # or --timings --timings
scope-profiler run --enable-tag fine_grain my_gvec_script.py  # or --enable-tag '*'
```

or, within the script:

```python
with ProfileManager.session(enable_tags=["fine_grain"]):  # or ["*"] for all opt-in tags
    ...
```

or set the environment variable `SCOPE_PROFILER_ENABLE_TAGS=fine_grain`.

When a region is not recorded, its time is attributed to the `(own)` time of its parent region in the summary.

### Profiling only BIEST

The region `call_BIEST` additionally carries the tag `biest`.
To record *only* the BIEST calls, filter the regions by this tag.
As `call_BIEST` is also a fine-grained region, the `fine_grain` tag has to be enabled as well:

```bash
scope-profiler run --tag biest --enable-tag fine_grain my_gvec_script.py
```

or, within the script:

```python
with ProfileManager.session(region_tags=["biest"], enable_tags=["fine_grain"]):
    ...
```

## Instrumented regions

Regions tagged `fine_grain` are only recorded when that tag is enabled.

| Region | Location | Tags |
|---|---|---|
| `run_stage` | `FixedBoundaryRun._run_stage`, `FreeBoundaryRun._run_stage` | |
| `diag_stage_eval` | evaluation of the radial diagnostics of the stage in `FixedBoundaryRun._run_stage` | |
| `free_boundary_loop` | loop over the free-boundary updates in `FreeBoundaryRun._run_stage` | |
| `solve_fixed_boundary_final` | final fixed-boundary minimization in `FreeBoundaryRun._run_stage` | |
| `update_diagnostics` | `FreeBoundaryRun._update_diagnostics` | `fine_grain` |
| `get_B2_fp` | `_get_B2_fp` (in `gvec.core.run.free_boundary`): squared exterior field at the plasma boundary | |
| `eval_coil_field` | coil field at the plasma boundary, in `_get_B2_fp` | `fine_grain` |
| `call_BIEST` | plasma contribution to the external field (BIEST), in `_get_B2_fp` | `fine_grain`, `biest` |
| `solve` | `MinimizationState.solve` | |
| `minimize` | `MinimizationState._minimize` | |
| `get_new_iota` | `MinimizationState._get_new_iota` | |
| `get_new_iota_evaluate` | `MinimizationState._get_new_iota_evaluate` | `fine_grain` |
| `eval_aux_near_axis` | evaluation near the axis, for the on-axis extrapolation, in `_get_new_iota_evaluate` | `fine_grain` |
| `eval_full_rho2` | evaluation on the full radial grid, in `_get_new_iota_evaluate` | `fine_grain` |
| `free_boundary_update` | `MinimizationState._free_boundary_update`: boundary push and fixed-boundary minimization | `fine_grain` |
| `bind` | `State.bind` (in `gvec.core.state._binding`): initialization of the FORTRAN library for a state | `fine_grain` |

With all regions enabled, a stage nests as follows (`…` repeats the subtree of the same region above):

```text
run_stage
├─ bind
├─ solve
│  ├─ minimize
│  └─ get_new_iota
│     └─ get_new_iota_evaluate
│        ├─ eval_aux_near_axis
│        └─ eval_full_rho2
├─ diag_stage_eval                  (fixed-boundary runs only)
├─ get_B2_fp                        (free-boundary runs only, from here on)
│  ├─ eval_coil_field
│  └─ call_BIEST
├─ update_diagnostics
├─ free_boundary_loop
│  ├─ free_boundary_update
│  │  └─ solve …
│  ├─ get_B2_fp …
│  └─ update_diagnostics
└─ solve_fixed_boundary_final
   └─ solve …
```

`bind` is also recorded outside of `run_stage`, whenever a state is bound to the FORTRAN library.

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

* Add new regions to the table and the call tree above.
