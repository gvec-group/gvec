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
        def profile(region_name=None):
            def decorator(func):
                return func

            return decorator if not callable(region_name) else region_name

        @staticmethod
        def region(region_name, functions=None):
            return contextlib.nullcontext()

        @staticmethod
        def setup(*args, **kwargs):
            pass

        @staticmethod
        def finalize(*args, **kwargs):
            pass
