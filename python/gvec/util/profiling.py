# Copyright (c) 2026 GVEC Contributors, Max Planck Institute for Plasma Physics
# License: MIT
"""gvec.util.profiling - compatibility shim for the optional scope-profiler dependency

Temporary compatibility shim: keep this module only until `scope-profiler`
is added to the official project requirements. It allows scripts to run
even when the optional dependency is not installed, but it should be
removed once that library is part of the standard dependency set. This is
only a stop-gap because `scope-profiler` already provides its own boolean
master switch.
"""

import contextlib

try:
    from scope_profiler import ProfileManager

    has_scope_profiler = True
except ImportError:
    has_scope_profiler = False

    class ProfileManager:
        """No-op stand-in when scope-profiler isn't installed."""

        @staticmethod
        def profile(region_name=None, tags=None, **kwargs):
            def decorator(func):
                return func

            return decorator if not callable(region_name) else region_name

        @staticmethod
        def region(region_name, functions=None, tags=None):
            return contextlib.nullcontext()

        @staticmethod
        def setup(*args, **kwargs):
            pass

        @staticmethod
        def finalize(*args, **kwargs):
            pass

        @staticmethod
        def session(*args, **kwargs):
            return contextlib.nullcontext()

        @staticmethod
        def register_opt_in_tag(*tags):
            pass


# Regions carrying this tag are fine-grained instrumentation (e.g. BIEST, coil-field
# evaluation). As an opt-in tag they are off in a default profiling run and recorded
# only when enabled: `ProfileManager.session(..., enable_tags=["*"])` (or `["fine_grain"]`).
FINE_GRAIN_TAG = "fine_grain"
ProfileManager.register_opt_in_tag(FINE_GRAIN_TAG)
