# Copyright (c) 2025 GVEC Contributors, Max Planck Institute for Plasma Physics
# License: MIT
"""The pyGVEC run script for running GVEC using stages and current optimization."""

import argparse
import contextlib
import logging

from pathlib import Path
from collections.abc import Sequence

import numpy as np
import xarray as xr
import gvec
from gvec.profiling import ProfileManager, FINE_GRAIN_TAG

# === Argument Parser === #

parser = argparse.ArgumentParser(
    prog="pygvec-run",
    formatter_class=argparse.RawDescriptionHelpFormatter,
    description="Run GVEC with a given parameterfile, optionally restarting from an existing statefile.\n\n"
    "When given an INI parameterfile, GVEC is called directly.\n"
    "With YAML and TOML parameterfiles, GVEC can be run in several stages and a current optimization with picard iterations can be performed.",
)
parser.add_argument("parameterfile", type=Path, help="input GVEC parameterfile")
parser.add_argument(
    "restart_statefile",
    type=Path,
    help="GVEC statefile to restart from (optional)",
    nargs="?",
)
parser.add_argument(
    "restart_parameterfile",
    type=Path,
    help="GVEC parameterfile to restart from (optional)",
    nargs="?",
)
param_type = parser.add_mutually_exclusive_group()
param_type.add_argument(
    "--ini",
    action="store_const",
    const="ini",
    dest="param_type",
    help="interpret GVEC parameterfile classicly (INI)",
)
param_type.add_argument(
    "--yaml",
    action="store_const",
    const="yaml",
    dest="param_type",
    help="interpret GVEC parameterfile as YAML",
)
param_type.add_argument(
    "--toml",
    action="store_const",
    const="toml",
    dest="param_type",
    help="interpret GVEC parameterfile as TOML",
)
verbosity = parser.add_mutually_exclusive_group()
verbosity.add_argument(
    "-v",
    "--verbose",
    action="count",
    default=0,
    help="verbosity level: -v for info, -vv for debug, -vvv for GVEC output",
)
verbosity.add_argument("-q", "--quiet", action="store_true", help="suppress output")
parser.add_argument(
    "-d",
    "--diagnostics",
    type=Path,
    default=None,
    help="output netCDF file for diagnostics",
)
parser.add_argument(
    "-p",
    "--plots",
    action="count",
    help="plot diagnostics (-pp for additional plots)",
)
parser.add_argument(
    "-k",
    "--keep",
    action="count",
    default=0,
    help="keep intermediate results: -k for the last restarts of each stage , -kk for all intermediate results",
)
parser.add_argument(
    "-t",
    "--timings",
    action="count",
    default=0,
    help="profile the run with scope-profiler and save the measurements to "
    "{ProjectName}_timings.h5: -t for the main regions, -tt to also record fine-grained "
    "regions; the summary's explanatory notes are omitted, view them with "
    "`scope-profiler inspect {ProjectName}_timings.h5`",
)

# === Script === #


@contextlib.contextmanager
def _timings_session(**session_kwargs):
    """Profile the enclosed block in a scope-profiler session and reset the profiler afterwards.

    A finalized session leaves the profiler active, so the instrumented regions would keep
    recording for the rest of the process (e.g. in a notebook, a driver script or a test suite).
    The reset only happens if the session was set up, so that an unrelated active profiler is
    not discarded when the setup fails.
    """
    session_started = False
    try:
        with ProfileManager.session(**session_kwargs):
            session_started = True
            yield
    finally:
        if session_started:
            ProfileManager.reset()


@gvec.errors.without_traceback
def main(args: Sequence[str] | argparse.Namespace | None = None):
    if not isinstance(args, argparse.Namespace):
        args = parser.parse_args(args)
    if args.param_type is None:
        args.param_type = args.parameterfile.suffix[1:]

    if args.param_type not in ["ini", "yaml", "toml"]:
        raise ValueError("Cannot determine parameterfile type")

    parameters = gvec.util.read_parameters(args.parameterfile)

    if args.quiet:
        logging.disable()
    if args.verbose == 0:
        loglevel = logging.WARNING
    elif args.verbose == 1:
        loglevel = logging.INFO
    elif args.verbose >= 2:
        loglevel = logging.DEBUG
        gvec.errors.ALWAYS_PRINT_FULL_TRACEBACK = True

    if args.keep == 0:
        keep_intermediates = None
    elif args.keep == 1:
        keep_intermediates = "stages"
    elif args.keep >= 2:
        keep_intermediates = "all"

    if args.restart_parameterfile:
        restart = gvec.load_state(args.restart_parameterfile, args.restart_statefile)
    elif args.restart_statefile:
        restart = args.restart_statefile
    else:
        restart = None

    if args.timings:
        profiling = _timings_session(
            file_path=f"{parameters.get('ProjectName', 'GVEC')}_timings.h5",
            enable_tags=[FINE_GRAIN_TAG] if args.timings >= 2 else None,
            verbose=not args.quiet,
            suppress_notes=True,
        )
    else:
        profiling = contextlib.nullcontext()

    with profiling:
        run_with_stages = gvec.run(
            parameters,
            restart,
            redirect_gvec_stdout=args.verbose < 3,
            quiet=args.quiet,
            parameter_format=args.param_type if args.param_type != "ini" else "toml",
            keep_intermediates=keep_intermediates,
            loglevel=loglevel,
        )

    if args.diagnostics:
        diagnostics = xr.merge(
            [run_with_stages.diagnostics_run, run_with_stages.diagnostics_minimizer]
        )
        diagnostics.to_netcdf(args.diagnostics)
    if args.plots:
        try:
            if run_with_stages.state.I_tor is not None and args.plots >= 2:
                fig_profiles = run_with_stages.plot_diagnostics_current_profiles()
                fig_profiles.savefig(
                    f"{run_with_stages._state_parameters['projectName']}_profiles.png"
                )
            fig_minimization = run_with_stages.plot_diagnostics_minimization()
            fig_minimization.savefig(
                f"{run_with_stages._state_parameters['projectName']}_iterations.png"
            )
        except ImportError as e:
            logging.debug(f"Plotting failed: {e}")
            logging.error("Plotting requires matplotlib, which is not installed.")


if __name__ == "__main__":
    exit(main())
