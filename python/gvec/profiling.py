# Copyright (c) 2026 GVEC Contributors, Max Planck Institute for Plasma Physics
# License: MIT
"""gvec.profiling - scope-profiler hooks shared across gvec

The profiling regions placed throughout gvec are inert unless profiling is enabled, either by
running GVEC with ``pygvec run --timings``, running the script with ``scope-profiler run``, or
within ``with ProfileManager.session(): ...``.
See the developer guide on profiling for the list of instrumented regions and the conventions
for adding new ones.
"""

from scope_profiler import ProfileManager

#: Regions carrying this tag are fine-grained instrumentation (e.g. BIEST, coil-field
#: evaluation). As an opt-in tag they are off in a default profiling run and recorded
#: only when enabled: ``ProfileManager.session(..., enable_tags=["*"])``
#: (or ``["fine_grain"]``), or ``scope-profiler run --enable-tag fine_grain``.
FINE_GRAIN_TAG = "fine_grain"
ProfileManager.register_opt_in_tag(FINE_GRAIN_TAG)
