# Copyright (c) 2025 GVEC Contributors, Max Planck Institute for Plasma Physics
# License: MIT
"""gist.py - generate GIST files to be used with GENE or GX."""

from typing import Literal, get_args
from collections.abc import Sequence, Mapping
from pathlib import Path
import logging
import argparse
import datetime
import re

import numpy as np
import xarray as xr
import f90nml
import matplotlib.pyplot as plt

import gvec

parser = argparse.ArgumentParser(
    prog="pygvec-to-gist",
    description="Produce a GIST file (for GENE or GX) from a GVEC state.",
)
parser.add_argument(
    "target",
    type=str,
    choices=["gene", "gx"],
    help="target gyrokinetic code / GIST format: 'gene' or 'gx'",
)
parser.add_argument(
    "--rundir",
    type=Path,
    help="GVEC run directory",
    default=Path("."),
)
srho = parser.add_mutually_exclusive_group(required=True)
srho.add_argument(
    "-s",
    type=float,
    help="position of the target flux surface (in normalized toroidal flux, 0 < s <= 1)",
)
srho.add_argument(
    "-r",
    "--rho",
    type=float,
    help="position of the target flux surface (in square root of the normalized toroidal flux, 0 < rho <= 1)",
)
parser.add_argument(
    "-a",
    "--alpha",
    type=str,
    default="0.0",
    help="fieldline label as float or multiple of pi (e.g. '0.0', '2pi', 'pi/2', default 0.0)",
)
parser.add_argument(
    "--npol",
    type=int,
    default=1,
    help="number of poloidal turns (default 1)",
)
parser.add_argument(
    "--gridpoints",
    type=int,
    default=None,
    help="number of grid points along the fieldline (default 128 (gene) or 129 (gx)), endpoint-exclusive for gene, endpoint-inclusive for gx",
)
RADIUS_TYPE = Literal["geometric", "cylindrical", "VMEC-like", "cross-section"]
RADIUS_CHOICES = get_args(RADIUS_TYPE)
parser.add_argument(
    "--radius",
    type=str,
    choices=RADIUS_CHOICES,
    default="geometric",
    help="definition of the major/minor radius to use: "
    "'geometric' (default) uses the length of the magnetic axis (as in GVEC), "
    "and 'cylindrical'/'VMEC-like' uses the average RZ-cross-section area. "
    "'cross-section' uses the frame-dependent cross-section area, identical to 'cylindrical' for cylindrical coordinates.",
)
parser.add_argument(
    "--MNfactor",
    type=int,
    default=3,
    help="multiplication factor for the maximum fourier modes for the boozer transform (default 3)",
)
parser.add_argument(
    "-x",
    "--flip",
    choices=["auto", "none", "pol", "tor", "both"],
    default=None,
    help="flip the poloidal or toroidal direction with respect to GVEC's Boozer coordinates; 'auto' determines the necessary flips to get positive toroidal and poloidal flux (default: 'auto' for gene, 'tor' for gx)",
)
parser.add_argument(
    "-o",
    "--outputfile",
    type=Path,
    help="output file name (default: '{projectname}_s{s}.gist-{target}.txt')",
    default=None,
)
parser.add_argument(
    "-p",
    "--plot",
    action="store_true",
    help="plot the output quantities ('{projectname}_s{s}.gist-{target}.png')",
)
parser.add_argument(
    "--projectname",
    type=str,
    help="override the project name for the output files (default: use GVEC state name)",
    default=None,
)
verbosity = parser.add_mutually_exclusive_group()
verbosity.add_argument(
    "-v",
    "--verbose",
    action="count",
    default=0,
    help="verbosity level: -v for info, -vv for debug",
)
verbosity.add_argument("-q", "--quiet", action="store_true", help="suppress output")

# === Main function === #


def warning_assert_allclose(logger, name, a, b, atol=1e-16):
    try:
        np.testing.assert_allclose(a, b, atol=atol)
    except AssertionError as e:
        logger.warning(f"Assertion for {name} failed{e}")


def determine_flip(state):
    """Determine the necessary flips to get coordiantes with positive toroidal and poloidal flux."""
    ev = state.evaluate("Phi", "chi", rho=1.0).squeeze()
    if ev.Phi.item() < 0 and ev.chi.item() < 0:
        return "both"
    elif ev.Phi.item() < 0:
        return "tor"
    elif ev.chi.item() < 0:
        return "pol"
    else:
        return "none"


def generate_fieldline_coordinates(
    state, s0, gridpoints, n_pol, flip, alpha, boozer_kwargs={}, endpoint=False
):
    rho = np.array([np.sqrt(s0)])  # radial position
    alpha = np.array([alpha])  # fieldline label
    # (poloidal) angle along the fieldline
    theta_B = np.linspace(-np.pi * n_pol, np.pi * n_pol, gridpoints, endpoint=endpoint)

    # flip theta_B: [-pi, pi) -> [pi, -pi)
    # this does not change the coordinate, only the order of evaluation
    if flip in ("pol", "both"):
        theta_B = -theta_B

    # evaluate the rotational transform (fieldline angle) on the desired surfaces
    iota = state.evaluate("iota", rho=rho, theta=None, zeta=None).iota

    # 3D toroidal and poloidal arrays that correspond to fieldline coordinates for each surface
    zeta_B = theta_B[None, :, None] / iota.data[:, None, None] - alpha[None, None, :]

    # create the grid
    ev = gvec.EvaluationsBoozer(
        rho=rho,
        theta_B=theta_B,
        zeta_B=zeta_B,
        state=state,
        radial_derivative=True,
        **boozer_kwargs,
    )

    # set the fiedline label as toroidal coordinate & index (not necessary, but good practice)
    ev["alpha"] = ("tor", alpha)
    ev["alpha"].attrs = dict(symbol=r"\alpha", long_name="fieldline label")
    ev = ev.set_coords("alpha").set_xindex("alpha")
    return ev


def compute_gist_quantities(
    target: Literal["gene", "gx"],
    ev,
    state,
    radius_method: RADIUS_TYPE,
    flip: Literal["none", "pol", "tor", "both"],
    npol: int,
):
    # === extract necessary quantities and convert to left-handed coordinates === #

    logger = logging.getLogger(__name__)

    state.compute(
        ev,
        "grad_rho",
        "grad_theta_B",
        "grad_zeta_B",
        "iota",
        "diota_dr",
        "p",
        "dp_dr",
        "Jac_B",
        "mod_B",
        "dmod_B_dr_B",
        "dmod_B_dt_B",
        "dmod_B_dz_B",
        "mu0",
    )

    ev = ev.squeeze()

    # === GVEC coordinates === #

    rho = ev.rho.item()
    theta = ev.theta_B
    alpha = ev.alpha.item()
    iota = ev.iota.item()
    diota_dr = ev.diota_dr.item()
    p = ev.p.item()
    dp_dr = ev.dp_dr.item()
    grad_rho = ev.grad_rho
    grad_theta = ev.grad_theta_B
    grad_zeta = ev.grad_zeta_B
    dmodB_drho = ev.dmod_B_dr_B
    dmodB_dtheta = ev.dmod_B_dt_B
    dmodB_dzeta = ev.dmod_B_dz_B
    Phi_edge = state.evaluate("Phi", rho=1.0, theta=None, zeta=None).Phi.item()
    mu0 = ev.mu0.item()
    modB = ev.mod_B
    Jac_B = ev.Jac_B  # only used for assertion

    if radius_method == "geometric":
        state.compute(ev, "r_minor", "r_major")
        a = ev.r_minor.item()
        rmajor = ev.r_major.item()
    elif radius_method in ["cylindrical", "VMEC-like"]:
        aux = state.evaluate("pos", "V", "Jac", rho="int", theta="int", zeta="int")
        R = np.sqrt(aux.pos.sel(xyz="x") ** 2 + aux.pos.sel(xyz="y") ** 2)
        A = gvec.volume_integral(aux.Jac / R) / (2 * np.pi)
        a = np.sqrt(A / np.pi).item()
        rmajor = (aux.V / (2 * np.pi * A)).item()
    elif radius_method == "cross-section":
        # not frame independent, but gives the same result as cylindrical for cylindrical coordinates
        aux = state.evaluate("Jac_l", "V", rho="int", theta="int", zeta="int")
        A = gvec.volume_integral(aux.Jac_l) / (2 * np.pi)
        a = np.sqrt(A / np.pi).item()
        rmajor = (aux.V / (2 * np.pi * A)).item()
    else:
        raise ValueError(
            f"radius_method must be 'geometric', 'cylindrical' / 'VMEC-like', or 'cross-section', got '{radius_method}'"
        )

    # === flipping coordinates === #

    if flip in ("tor", "both"):
        iota = -iota
        diota_dr = -diota_dr
        grad_zeta = -grad_zeta
        dmodB_dzeta = -dmodB_dzeta
        Phi_edge = -Phi_edge
        Jac_B = -Jac_B
    if flip in ("pol", "both"):
        theta = -theta
        iota = -iota
        diota_dr = -diota_dr
        grad_theta = -grad_theta
        dmodB_dtheta = -dmodB_dtheta
        Jac_B = -Jac_B

    # === fieldline coordinates === #

    grad_alpha = -theta / iota**2 * diota_dr * grad_rho + 1 / iota * grad_theta - grad_zeta
    grad_phi = grad_theta

    dmodB_drhoa = dmodB_drho - theta / iota**2 * diota_dr * dmodB_dzeta
    dmodB_dalpha = -dmodB_dzeta
    dmodB_dphi = dmodB_dtheta + 1 / iota * dmodB_dzeta

    grr = xr.dot(grad_rho, grad_rho, dims="xyz")  # g^{\rho\rho}
    gra = xr.dot(grad_rho, grad_alpha, dims="xyz")  # g^{\rho\alpha}
    grp = xr.dot(grad_rho, grad_phi, dims="xyz")  # g^{\rho\phi_\alpha}
    gap = xr.dot(grad_alpha, grad_phi, dims="xyz")  # g^{\alpha\phi_\alpha}
    gaa = xr.dot(grad_alpha, grad_alpha, dims="xyz")  # g^{\alpha\alpha}

    # === GIST quantities === #

    ngrad_x1 = a * grad_rho
    ngrad_x2 = a * rho * iota * grad_alpha
    ngrad_x3 = a * grad_phi

    g11 = xr.dot(ngrad_x1, ngrad_x1, dims="xyz")
    warning_assert_allclose(logger, "g11", g11, a**2 * grr)
    g12 = xr.dot(ngrad_x1, ngrad_x2, dims="xyz")
    warning_assert_allclose(logger, "g12", g12, a**2 * rho * iota * gra)
    g22 = xr.dot(ngrad_x2, ngrad_x2, dims="xyz")
    warning_assert_allclose(logger, "g22", g22, a**2 * rho**2 * iota**2 * gaa)
    Jac = 1 / xr.dot(ngrad_x1, xr.cross(ngrad_x2, ngrad_x3, dim="xyz"), dim="xyz")
    warning_assert_allclose(logger, "Jac", Jac, Jac_B / (rho * iota * a**3))

    Bref = 2 * Phi_edge / a**2
    logger.debug(f"Bref = {Bref} T")
    L1 = -1 / (Bref * rho * iota)
    L1 *= dmodB_dalpha + dmodB_dphi * ((grr * gap - gra * grp) / (grr * gaa - gra * gra))
    L2 = 1 / Bref
    L2 *= dmodB_drhoa + dmodB_dphi * ((gaa * grp - gra * gap) / (grr * gaa - gra * gra))
    q0 = 1 / iota
    shat = -rho / iota * diota_dr
    if target == "gene":
        bhat = modB / Bref
        bhat_phi = dmodB_dphi / Bref
        betahat = p * mu0 / Bref**2
        phat = -(a**4) * mu0 / (2 * Phi_edge * np.abs(Phi_edge)) * dp_dr

        params = dict(
            s0=rho**2,  # radial position in normalized toroidal flux
            my_dpdx=phat,
            q0=q0,  # safety factor
            shat=shat,
            Lref=a,  # effective minor radius
            Bref=Bref,  # reference magnetic field
            n0_global=state.nfp,  # number of field periods
            beta=betahat,  # plasma beta / normalized pressure
            gridpoints=theta.size,  # number of points along fieldline / parallel resolution
            n_pol=npol,  # number of poloidal turns
        )
        params["!alpha"] = alpha  # fieldline label
        params["!gvec_version"] = gvec.__version__
        params["!gvec_projectname"] = state.name  # project name of the input GVEC state
        params["!gvec_datetime"] = datetime.datetime.now().isoformat(
            sep=" ", timespec="seconds"
        )
        params["!gvec_flip"] = flip
        data = np.array([g11, g12, g22, bhat, Jac, L2, -L1, bhat_phi])
    elif target == "gx":
        theta_npol = theta / npol
        Bhat = modB / Bref
        bmag = np.abs(Bhat)
        sigma = Phi_edge / np.abs(Phi_edge)
        logger.debug(f"Phi_edge = {Phi_edge} → sigma = {sigma}")
        gds21 = -sigma * shat * g12
        gds22 = shat**2 * g11
        gds2 = g22
        gbdrift = -2 * sigma * L2 / np.abs(Bhat)
        gbdrift0 = 2 * shat * L1 / np.abs(Bhat)
        dpdx = -mu0 * a**4 * dp_dr / (2 * Phi_edge**2)
        cvdrift = -2 * sigma * L2 / np.abs(Bhat) + dpdx / Bhat**2
        # cvdrift0 = gbdrift0
        grho = np.sqrt(g11)
        drhodpsi = 1 / (2 * rho * np.abs(Phi_edge))
        gradpar = np.mean(1 / (np.abs(Jac) * Bhat**2)).item()

        params = dict(
            ntheta=theta.size,
            npol=npol,
            desired_normalized_toroidal_flux=rho**2,
            q=q0,
            shat=shat,
            alpha=alpha,
            Rmaj=rmajor,
            nfp=state.nfp,
            zeta_center=alpha * q0,
            drhodpsi=drhodpsi,
            gradpar=gradpar,
        )
        data = np.array(
            [theta_npol, bmag, grho, gds2, gds21, gds22, gbdrift, gbdrift0, cvdrift]
        )
    return params, data


def plot_gene(projectname: str, params: Mapping, data: np.ndarray):
    n_pol = params["n_pol"]
    gridpoints = params["gridpoints"]
    s = params["s0"]

    names = [
        r"$g^{11}$",
        r"$g^{12}$",
        r"$g^{22}$",
        r"$B/B_{ref}$",
        r"$\mathcal{J}$",
        r"$L_2$",
        r"$-L_1$",
        r"$\frac{\partial B}{\partial \theta}/B_{ref}$",
    ]
    theta = np.linspace(-np.pi * n_pol, np.pi * n_pol, gridpoints, endpoint=False)
    fig, axs = plt.subplots(2, 4, figsize=(12, 4), layout="constrained", sharex=True)
    for ax, name, d in zip(axs.ravel(), names, data):
        ax.plot(theta, d, "k-")
        ax.set(
            title=name,
            xlabel=r"$\theta$",
            xticks=np.linspace(-np.pi * n_pol, np.pi * n_pol, 5),
            xticklabels=[f"${x:.1f}\\pi$" for x in np.linspace(-n_pol, n_pol, 5)],
        )
    fig.suptitle(f"GIST-GENE output for {projectname} at $s={s:.2f}$")
    return fig


def plot_gx(projectname: str, params: Mapping, data: np.ndarray):
    npol = params["npol"]
    ntheta = params["ntheta"]
    s = params["desired_normalized_toroidal_flux"]

    names = [
        r"$\hat{B}$",
        r"grho",
        r"gds2",
        r"gds21",
        r"gds22",
        r"gbdrift",
        r"gbdrift0",
        r"cvdrift",
    ]
    theta = np.linspace(-np.pi * npol, np.pi * npol, ntheta, endpoint=True)
    fig, axs = plt.subplots(2, 4, figsize=(12, 4), layout="constrained", sharex=True)
    for ax, name, d in zip(axs.ravel(), names, data[1:]):
        ax.plot(theta, d, "k-")
        ax.set(
            title=name,
            xlabel=r"$\theta$",
            xticks=np.linspace(-np.pi * npol, np.pi * npol, 5),
            xticklabels=[f"${x:.1f}\\pi$" for x in np.linspace(-npol, npol, 5)],
        )
    fig.suptitle(f"GIST-GX output for {projectname} at $s={s:.2f}$")
    return fig


def gvec_to_gist(
    state: gvec.State,
    target: Literal["gene", "gx"],
    filename: str | Path,
    s0: float,
    alpha: float,
    gridpoints: int,
    n_pol: int = 1,
    radius: RADIUS_TYPE = "geometric",
    flip: Literal["auto", "none", "pol", "tor", "both"] = "auto",
    plotfile: str | Path | None = None,
    boozer_kwargs={},
):
    logger = logging.getLogger(__name__)

    # === parse arguments === #
    if target not in ("gene", "gx"):
        raise ValueError("target must be 'gene' or 'gx'")
    if radius not in RADIUS_CHOICES:
        raise ValueError(f"radius must be one of {', '.join(RADIUS_CHOICES)}, got '{radius}'")
    if flip not in ("auto", "none", "pol", "tor", "both"):
        raise ValueError(f"flip must be 'auto', 'none', 'pol', 'tor' or 'both', got '{flip}'")
    if not (0 < s0 <= 1):
        raise ValueError("s0 must be in (0, 1]")
    if not (isinstance(filename, str) or isinstance(filename, Path)):
        raise ValueError("name must be a string or Path")

    if flip == "auto":
        flip = determine_flip(state)
        logger.info(f"determined flip='{flip}' for positive fluxes")

    logger.info("generating fieldline coordinates")
    if target == "gene":
        ev = generate_fieldline_coordinates(
            state, s0, gridpoints, n_pol, flip, alpha, boozer_kwargs=boozer_kwargs
        )
    elif target == "gx":
        if gridpoints % 2 != 1:
            logger.warning(
                f"Number of points in parallel direction (gridpoints, ntheta) is {gridpoints}, which is not odd!"
            )
        ev = generate_fieldline_coordinates(
            state,
            s0,
            gridpoints,
            n_pol,
            flip,
            alpha,
            boozer_kwargs=boozer_kwargs,
            endpoint=True,
        )
    logger.info("done")

    params, data = compute_gist_quantities(target, ev, state, radius, flip, n_pol)
    logger.info("computed GIST quantities")
    if plotfile is not None:
        if target == "gene":
            plot_gene(state.name, params, data).savefig(plotfile)
        elif target == "gx":
            plot_gx(state.name, params, data).savefig(plotfile)
        logger.info(f"saved plot to '{plotfile}'")

    if target == "gene":
        nml = f90nml.Namelist(dict(parameters=params))
        with open(filename, "w") as file:
            nml.write(file)
            np.savetxt(file, np.asarray(data).T, fmt="%20.10E", delimiter="")
    elif target == "gx":
        with open(filename, "w") as file:
            np.savetxt(file, np.asarray(data).T, fmt="%20.10E", delimiter="")
            for key, value in params.items():
                file.write(f"{key} = {value}\n")
    logger.info(f"wrote GIST file to '{filename}'")


def main(args: Sequence[str] | argparse.Namespace | None = None):
    if not isinstance(args, argparse.Namespace):
        args = parser.parse_args(args)

    gvec.util.logging_setup()
    logger = logging.getLogger("gvec")
    if args.quiet:
        logging.disable()
    elif args.verbose >= 2:
        logger.setLevel(logging.DEBUG)
    elif args.verbose == 1:
        logger.setLevel(logging.INFO)
    logger.debug(f"parsed args: {args}")

    state = gvec.find_state(args.rundir)

    if args.s is not None:
        s = args.s
    else:
        s = args.rho**2

    if m := re.match(
        r"^\s*([+-]?\d*\.?\d*)?\s*\*?\s*(pi|π)?(?:\s*\/\s*(\d+\.?\d*)?)?\s*$",
        args.alpha,
        re.IGNORECASE,
    ):
        # matches patterns like "0.5", "-pi", "pi/2", "2π"
        if m.group(1) in (None, ""):
            alpha = 1.0
        elif m.group(1) == "-":
            alpha = -1.0
        else:
            alpha = float(m.group(1))
        if m.group(2) not in (None, ""):
            alpha *= np.pi
        if m.group(3) not in (None, ""):
            alpha /= float(m.group(3))
        logger.debug(f"parsed alpha: '{args.alpha}' → {alpha}")
    else:
        raise ValueError(f"unable to parse alpha value '{args.alpha}'")

    if args.gridpoints is None:
        if args.target == "gene":
            args.gridpoints = 128
        elif args.target == "gx":
            args.gridpoints = 129
        logger.info(f"using default gridpoints={args.gridpoints}")

    if args.flip is None:
        if args.target == "gene":
            args.flip = "auto"
        elif args.target == "gx":
            args.flip = "tor"
        logger.info(f"using default flip='{args.flip}'")

    if args.projectname is None:
        args.projectname = state.name
    if args.outputfile is None:
        args.outputfile = f"{args.projectname}_s{int(s * 100):03d}.gist-{args.target}.txt"

    plotfile = (
        f"{args.projectname}_s{int(s * 100):03d}.gist-{args.target}.png" if args.plot else None
    )

    gvec_to_gist(
        state=state,
        target=args.target,
        filename=args.outputfile,
        s0=s,
        alpha=alpha,
        gridpoints=args.gridpoints,
        n_pol=args.npol,
        flip=args.flip,
        radius=args.radius,
        plotfile=plotfile,
        boozer_kwargs=dict(MNfactor=args.MNfactor),
    )


if __name__ == "__main__":
    exit(main())
