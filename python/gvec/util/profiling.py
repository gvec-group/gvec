# Copyright (c) 2026 GVEC Contributors, Max Planck Institute for Plasma Physics
# License: MIT
"""gvec.util.profiling - scope-profiler hooks shared across gvec"""

from scope_profiler import ProfileManager

# Regions carrying this tag are fine-grained instrumentation (e.g. BIEST, coil-field
# evaluation). As an opt-in tag they are off in a default profiling run and recorded
# only when enabled: `ProfileManager.session(..., enable_tags=["*"])` (or `["fine_grain"]`).
FINE_GRAIN_TAG = "fine_grain"
ProfileManager.register_opt_in_tag(FINE_GRAIN_TAG)
