# Copyright (c) 2025 GVEC Contributors, Max Planck Institute for Plasma Physics
# License: MIT
"""The pyGVEC executable"""

# === Imports === #

import argparse
from collections.abc import Sequence

import gvec
from gvec.scripts import cas3d, convert, convert_wout, gist, info, quasr, run, toparaview, visu

# === Arguments === #

parser = argparse.ArgumentParser(
    prog="pygvec",
    description=f"GVEC: a flexible 3D MHD equilibrium solver\npyGVEC v{gvec.__version__}",
)
subparsers = parser.add_subparsers(
    title="mode",
    description="which mode/subcommand to run",
    dest="mode",
    metavar="MODE",
    required=True,
)
parser.add_argument(
    "-V",
    "--version",
    action="version",
    version=gvec.util.version_info(),
)

# --- scripts --- #

scripts = {}
for mode, module in [
    ("run", run),
    ("convert-params", convert),
    ("convert-wout", convert_wout),
    ("load-quasr", quasr),
    ("to-cas3d", cas3d),
    ("to-gist", gist),
    ("info", info),
    ("visu", visu),
    ("to-paraview", toparaview),
]:
    scripts[mode] = module.main
    subparsers.add_parser(
        mode,
        help=module.parser.description.splitlines()[0],
        description=module.parser.description,
        usage=module.parser.usage,
        formatter_class=module.parser.formatter_class,
        parents=[module.parser],
        add_help=False,
    )


# === Script === #


def main(args: Sequence[str] | argparse.Namespace | None = None):
    gvec.util.logging_setup()

    if not isinstance(args, argparse.Namespace):
        args = parser.parse_args(args)

    return scripts[args.mode](args)


if __name__ == "__main__":
    exit(main())
