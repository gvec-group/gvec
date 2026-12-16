# Copyright (c) 2025 GVEC Contributors, Max Planck Institute for Plasma Physics
# License: MIT
"""GVEC Postprocessing - Compute Functions"""

from typing import TypeAlias, Literal
from collections.abc import Sequence, Collection, Mapping, MutableMapping, Callable
import logging
import inspect
import re

import numpy as np
import xarray as xr

import gvec.fourier

# === Globals === #

__all__ = [
    "table_of_quantities",
    "register",
    "compute",
    "radial_integral",
    "poloidal_integral",
    "toroidal_integral",
    "fluxsurface_integral",
    "volume_integral",
    "Evaluations",
    "EvaluationsBoozer",
    "EvaluationsPEST",
    "evaluate",
    "evaluate_sfl",
    "ev2ft",
    "ft_autoremove",
]
QUANTITIES = {}  # dictionary to store the registered quantities (compute functions)
logger = logging.getLogger(__name__)

EXTRAPOLATE_RHO = 1.1e-4  # the extrapolation is done using the values at EXTRAPOLATE_RHO, 2 * EXTRAPOLATE_RHO and 3 * EXTRAPOLATE_RHO


# === helpers ========================================================================== #


rtz_symbols = {"r": r"\rho", "t": r"\theta", "z": r"\zeta"}
rtz_directions = {"r": "radial", "t": "poloidal", "z": "toroidal"}
rtz_variables = {"r": "rho", "t": "theta", "z": "zeta"}


def latex_partial(var, deriv):
    return rf"\frac{{\partial {var}}}{{\partial {rtz_symbols[deriv]}}}"


def latex_partial2(var, deriv1, deriv2):
    if deriv1 == deriv2:
        return rf"\frac{{\partial^2 {var}}}{{\partial {rtz_symbols[deriv1]}^2}}"
    return rf"\frac{{\partial^2 {var}}}{{\partial {rtz_symbols[deriv1]}\partial {rtz_symbols[deriv2]}}}"


def latex_partial_smart(var, deriv):
    if len(deriv) == 1:
        return latex_partial(var, deriv[0])
    elif len(deriv) == 2:
        return latex_partial2(var, deriv[0], deriv[1])
    raise TypeError(f"can only handle derivatives up to length 2, got '{deriv}'")


def derivative_name_smart(name, deriv):
    if len(deriv) == 1:
        return f"{rtz_directions[deriv[0]]} derivative of the {name}"
    elif len(deriv) == 2:
        if deriv[0] == deriv[1]:
            return f"second {rtz_directions[deriv[0]]} derivative of the {name}"
        return f"{rtz_directions[deriv[0]]}-{rtz_directions[deriv[1]]} derivative of the {name}"
    raise TypeError(f"can only handle derivatives up to length 2, got '{deriv}'")


# === Register Compute Functions === #


def register(
    quantities: None | str | Collection[str] = None,
    requirements: Collection[str] = (),
    integration: Collection[str] = (),
    attrs: Mapping = {},
    registry: MutableMapping | None = None,
):
    """Function decorator to register equilibrium quantities.

    The quantity (compute function) is registered in the QUANTITIES dictionary.
    It contains:

    * a function pointer
    * the name of the computed quantities (used as key in QUANTITIES)
    * the names of required quantities (that should be computed before)
    * the names of the integration axes required for the computation
    * the attributes of the computed quantity (``long_name``, ``symbol``, etc.)
    """
    from gvec.core.state import State

    if registry is None:
        registry = QUANTITIES

    def _register(
        func: (Callable[[xr.Dataset], xr.Dataset] | Callable[[xr.Dataset, State], xr.Dataset]),
    ):
        nonlocal quantities, requirements, integration, attrs
        if quantities is None:
            quantities = [func.__name__]
        if isinstance(quantities, str):
            quantities = [quantities]
        func.quantities = quantities
        func.requirements = requirements
        func.integration = integration
        if len(quantities) == 1 and quantities[0] not in attrs:
            attrs = {quantities[0]: attrs}
        func.attrs = attrs

        for q in quantities:
            if q in registry:
                logger.warning(f"A quantity `{q}` is already registered.")
            registry[q] = func
        return func

    return _register


def table_of_quantities(
    markdown: bool = False, registry: Mapping | None = None, keys: Sequence[str] | None = None
):
    """
    Generate a table of computable quantities.

    Parameters
    ----------
    markdown : bool, optional
        If True, return the table as a Ipython.Markdown object. Otherwise, return the table as a string.
    registry : Mapping | None, optional
        The registry of computable quantities to use.
        Default: the ``gvec.core.compute.QUANTITIES`` registry used to evaluate a gvec.State object.
    keys: Sequence[str] | None, optional
        The keys of the quantities to include in the table. If None, all quantities in the registry are included.

    Returns
    -------
    str or IPython.display.Markdown
        The table of quantities. If `markdown` is True, the table is returned as an instance of
        IPython.display.Markdown. Otherwise, the table is returned as a string.

    Notes
    -----
    This method generates a table of quantities based on the attributes of the registered quantities.
    The table includes the label, long name, and symbol of each quantity.
    """
    if registry is None:
        registry = QUANTITIES
    if keys is None:
        keys = sorted(registry.keys())

    lines = []
    for key in keys:
        func = registry[key]
        long_name = func.attrs[key].get("long_name", "")
        symbol = func.attrs[key].get("symbol", "")
        symbol = "$" + symbol.replace("|", r"\|") + "$"
        lines.append((f"`{key}`", long_name, symbol))
    sizes = [max(len(s) for s in col) for col in zip(*lines)]
    txt = f"| {'label':^{sizes[0]}s} | {'long name':^{sizes[1]}s} | {'symbol':^{sizes[2]}s} |\n"
    txt += f"| :{'-' * (sizes[0] - 1)} | :{'-' * (sizes[1] - 1)} | :{'-' * (sizes[2] - 1)} |\n"
    for line in lines:
        txt += f"| {line[0]:^{sizes[0]}s} | {line[1]:^{sizes[1]}s} | {line[2]:^{sizes[2]}s} |\n"
    if markdown:
        from IPython.display import Markdown

        return Markdown(txt)
    else:
        return txt


def compute(
    ev: xr.Dataset,
    *quantities: str,
    state=None,
    registry: Mapping | None = None,
) -> xr.Dataset:
    """
    Compute the target quantity and add it to the given evaluation dataset.

    This method will recursively determine prerequisites, compute them and add them to the dataset as needed.

    The ``state`` object is only required for quantities which do not only depend on already computed quantities.
    This includes quantities which require auxiliary computations, like integral quantities.

    Parameters
    ----------
    ev : xr.Dataset
        The evaluation dataset with the target grid ``(rad, pol, tor)``, coordinates ``(rho, theta, zeta)`` and possibly some precomputed quantities.
    *quantities : str
        One or more names of the quantities to compute.
        See the :ref:`default table of available quantities <table-of-quantities>`
        or call ``table_of_quantities`` to see all options.
    state : gvec.State | None, optional
        A gvec.State object that can be used by quantities which require it. Not necessary if the desired quantities only depend on already computed quantities.
    registry : Mapping | None, optional
        The registry of computable quantities to use.
        Default: the ``gvec.core.compute.QUANTITIES`` registry used to evaluate a gvec.State object.

    Note
    ----
    Values at ``rho=0.0`` can be incorrect due to the coordinate singularity (``Jac=0``) there.
    Use ``evaluate_on_axis`` for quadratic extrapolation from off-axis values.

    See Also
    --------
    evaluate: create a new grid in logical coordinates and compute target quantities.
    evaluate_sfl: create a new grid in straight-fieldline coordinates and compute target quantities.
    gvec.core.state.State.evaluate: this function as a method of gvec.State.
    """
    if registry is None:
        registry = QUANTITIES

    for quantity in quantities:
        # --- get the compute function --- #
        if quantity in ev:
            continue  # already computed
        if quantity not in registry:
            from difflib import SequenceMatcher

            candidate = max(
                registry.keys(), key=lambda q: SequenceMatcher(None, q, quantity).ratio()
            )
            raise KeyError(
                f"The quantity `{quantity}` is not registered. Maybe you meant `{candidate}`?"
            )
        func = registry[quantity]
        # --- handle special cases --- #
        # if dLA_dr is requested (and not already present), but LA is already present - this is currently only possible with the boozer transform
        if m := re.match(r"dLA_d([rtz]{1,2})", quantity):
            if "r" in m.group(1) and "LA" in ev:
                raise ValueError(
                    f"Cannot compute `{quantity}` as it is a radial derivative of lambda, as lambda was recomputed on a surface with a boozer transform, "
                    "without finite difference radial derivatives."
                )

        # --- handle integration --- #
        # we assume the dimensions are {rad, pol, tor} or {pol, tor}
        # we don't assume which coordinates are associated with which dimensions
        # in particular: (rho, theta, zeta), (rho, theta_B, zeta_B), (rho, alpha, phi_alpha) are all expected
        # some quantities may require integration points in any of {rho, theta, zeta}
        # if the integration points are not present we will create an auxiliary dataset with integration points
        auxcoords = {
            i
            for i in func.integration
            if i not in ev
            or "integration_points" not in ev[i].attrs
            or ev[i].attrs["integration_points"] == "False"
        }
        if auxcoords:
            # --- auxiliary dataset for integration --- #
            logger.debug(
                f"Using auxiliary dataset with integration points in {auxcoords} to compute {quantity}."
            )
            if auxcoords > {"rho", "theta", "zeta"}:
                raise ValueError(
                    f"Unsupported integration coordinates for auxiliary dataset: {auxcoords}"
                )
            rho = "int" if "rho" in auxcoords else ev.rho if "rho" in ev else None
            theta = "int" if "theta" in auxcoords else ev.theta if "theta" in ev else None
            zeta = "int" if "zeta" in auxcoords else ev.zeta if "zeta" in ev else None
            obj = Evaluations(rho=rho, theta=theta, zeta=zeta, state=state)
        else:
            obj = ev
        # --- handle requirements --- #
        compute(obj, *func.requirements, state=state, registry=registry)
        # --- compute the quantity --- #
        with xr.set_options(keep_attrs=True):
            if "state" in inspect.signature(func).parameters:
                if state is None:
                    raise ValueError(
                        f"Computation of the quantity `{func.__name__}` requires a state object."
                    )
                func(obj, state)
            else:
                func(obj)
        # --- set attributes --- #
        for q in func.quantities:
            if q in func.attrs:
                obj[q].attrs.update(func.attrs[q])
        # --- handle auxiliary integration dataset --- #
        if auxcoords:
            for q in obj:
                if "weight" in q:
                    continue
                if any([c in auxcoords for c in obj[q].coords]):
                    continue
                ev[q] = (obj[q].dims, obj[q].data, obj[q].attrs)


# === Integrals === #


def radial_integral(quantity: xr.DataArray):
    """Compute the radial integral/average of the given quantity."""
    # --- check for integration points --- #
    if "rad_weight" not in quantity.coords:
        raise ValueError("Radial integral requires integration weights for `rad`.")
    # --- integrate --- #
    return (quantity * quantity.rad_weight).sum("rad")


def poloidal_integral(quantity: xr.DataArray):
    """Compute the poloidal (along theta) integral/average of the given quantity."""
    # --- check for integration points --- #
    if "pol_weight" not in quantity.coords:
        raise ValueError("Poloidal integral requires integration weights for `pol`.")
    # --- integrate --- #
    return (quantity * quantity.pol_weight).sum("pol")


def toroidal_integral(quantity: xr.DataArray):
    """Compute the toroidal (along zeta) integral/average of the given quantity."""
    # --- check for integration points --- #
    if "tor_weight" not in quantity.coords:
        raise ValueError("Toroidal integral requires integration weights for `tor`.")
    # --- integrate --- #
    return (quantity * quantity.tor_weight).sum("tor")


def fluxsurface_integral(quantity: xr.DataArray):
    """Compute the flux surface integral of the given quantity."""
    # --- check for integration points --- #
    if "pol_weight" not in quantity.coords or "tor_weight" not in quantity.coords:
        raise ValueError(
            "Flux surface average requires integration weights for theta and zeta."
        )
    # --- integrate --- #
    return (quantity * quantity.pol_weight * quantity.tor_weight).sum(("pol", "tor"))


def volume_integral(
    quantity: xr.DataArray,
):
    """Compute the volume integral of the given quantity."""
    # --- check for integration points --- #
    if (
        "rad_weight" not in quantity.coords
        or "pol_weight" not in quantity.coords
        or "tor_weight" not in quantity.coords
    ):
        raise ValueError(
            "Volume integral requires integration weights for rho, theta and zeta."
        )
    # --- integrate --- #
    return (quantity * quantity.rad_weight * quantity.pol_weight * quantity.tor_weight).sum(
        ("rad", "pol", "tor")
    )


# === Factories for evaluation Datasets & Boozer transform === #

CoordinateSpec: TypeAlias = int | float | xr.DataArray | np.ndarray | Sequence


def Evaluations(
    rho: Literal["int"] | CoordinateSpec | None = "int",
    theta: Literal["int"] | CoordinateSpec | None = "int",
    zeta: Literal["int"] | CoordinateSpec | None = "int",
    state=None,
    nfp: int | None = None,
):
    coords = {}
    # --- get integration points --- #
    if state is not None:
        intp = [state.get_integration_points(q) for q in ["X1", "X2", "LA"]]
        if nfp is not None:
            logging.warning("Both `state` and `nfp` are provided. Disregarding `nfp`.")
        nfp = state.nfp
    # --- parse coordinates --- #
    match rho:
        case xr.DataArray():
            coords["rho"] = rho
        case str() if rho == "int":
            if state is None:
                raise ValueError("Integration points require a state object.")
            if any([not np.allclose(intp[0][j], intp[i][j]) for i in (1, 2) for j in (0, 1)]):
                raise ValueError("Integration points for rho do not align for X1, X2 and LA.")
            coords["rho"] = ("rad", intp[0][0])
            coords["rad_weight"] = ("rad", intp[0][1])
        case np.ndarray() | Sequence():
            coords["rho"] = ("rad", rho)
        case int() as num:
            coords["rho"] = ("rad", np.linspace(0, 1, num))
        case float():
            coords["rho"] = ("rad", np.array([rho]))
        case None:
            pass
        case _:
            raise ValueError(f"Could not parse rho, got {rho}.")
    match theta:
        case xr.DataArray():
            coords["theta"] = theta
        case str() if theta == "int":
            if state is None:
                raise ValueError("Integration points require a state object.")
            if any([not np.allclose(intp[0][j], intp[i][j]) for i in (1, 2) for j in (2, 3)]):
                raise ValueError("Integration points for theta do not align for X1, X2 and LA.")
            coords["theta"] = (
                "pol",
                state._get_angle_integration_points()[0],
            )
            coords["pol_weight"] = intp[0][3]
        case np.ndarray() | Sequence():
            coords["theta"] = ("pol", theta)
        case int() as num:
            coords["theta"] = ("pol", np.linspace(0, 2 * np.pi, num, endpoint=False))
        case float():
            coords["theta"] = ("pol", np.array([theta]))
        case None:
            pass
        case _:
            raise ValueError(f"Could not parse theta, got {theta}.")
    match zeta:
        case xr.DataArray():
            coords["zeta"] = zeta
        case str() if zeta == "int":
            if state is None:
                raise ValueError("Integration points require a state object.")
            if any([not np.allclose(intp[0][j], intp[i][j]) for i in (1, 2) for j in (4, 5)]):
                raise ValueError("Integration points for zeta do not align for X1, X2 and LA.")
            coords["zeta"] = (
                "tor",
                state._get_angle_integration_points()[1],
            )
            coords["tor_weight"] = intp[0][5]
        case np.ndarray() | Sequence():
            coords["zeta"] = ("tor", zeta)
        case int() as num:
            if nfp is None:
                raise ValueError("Automatic bounds for zeta require `nfp`.")
            coords["zeta"] = (
                "tor",
                np.linspace(0, 2 * np.pi / nfp, num, endpoint=False),
            )
        case float():
            coords["zeta"] = ("tor", np.array([zeta]))
        case None:
            pass
        case _:
            raise ValueError(f"Could not parse zeta, got {zeta}.")

    # --- init Dataset --- #
    ds = xr.Dataset(coords=coords)

    # --- set attributes & indices --- #
    if "rho" in ds:
        ds.rho.attrs["long_name"] = "Logical radial coordinate"
        ds.rho.attrs["symbol"] = r"\rho"
        ds.rho.attrs["integration_points"] = str(isinstance(rho, str) and rho == "int")
        if ds.rho.dims == ("rad",):
            ds = ds.set_xindex("rho")
    if "theta" in ds:
        ds.theta.attrs["long_name"] = "Logical poloidal angle"
        ds.theta.attrs["symbol"] = r"\theta"
        ds.theta.attrs["integration_points"] = str(isinstance(theta, str) and theta == "int")
        if ds.theta.dims == ("pol",):
            ds = ds.set_xindex("theta")
    if "zeta" in ds:
        ds.zeta.attrs["long_name"] = "Logical toroidal angle"
        ds.zeta.attrs["symbol"] = r"\zeta"
        ds.zeta.attrs["integration_points"] = str(isinstance(zeta, str) and zeta == "int")
        if ds.zeta.dims == ("tor",):
            ds = ds.set_xindex("zeta")

    if (
        "theta" in ds
        and "zeta" in ds
        and set(ds.theta.dims) >= {"pol", "tor"}
        and set(ds.zeta.dims) >= {"pol", "tor"}
    ):
        ds = ds.set_xindex("theta", "zeta")
    return ds


def EvaluationsBoozer(
    rho: Literal["int"] | CoordinateSpec,
    theta_B: CoordinateSpec,
    zeta_B: CoordinateSpec,
    state,
    radial_derivative: bool = True,
    epsilon_FD: float = 1e-8,
    **boozer_kwargs,
):
    """Create an Evaluations dataset with a grid in Boozer coordinates.

    This factory function generates a mesh in logical coordinates (rho, theta, zeta) based on a grid in Boozer coordinates.
    The grid has dimensions ("rad", "pol", "tor"), corresponding to the radial, poloidal, and toroidal directions.

    If a 2D or 3D array for theta_B or zeta_B is passed, the corresponding coordinate for the poloidal/toroidal dimension
    needs to be set manually afterwards (e.g. `ev["alpha"] = ("pol", values)` and `ev = ev.set_coords("alpha").set_xindex("alpha")`).

    Parameters
    ----------
    rho : "int" | int | float | 1D array (DataArray, ndarray, list)
        The specification of the radial, radius-like coordinate. "int" will use the integration points from the state object.
        Values need to be within ``[1e-4, 1.0]`` or ``0.0``, as the boozer transform requires a flux surface.
        For ``rho=0.0``, the boozer transform is quadratically extrapolated from the values at ``rho~1e-4``.
    theta_B : int | float | 1D, 2D or 3D array (DataArray, ndarray, list)
        The specification of the poloidal, angle-like Boozer coordinate.
        1D assumes dimension "pol", 2D assumes ("pol", "tor"), 3D assumes ("rad", "pol", "tor").
    zeta_B : int | float | 1D, 2D or 3D array (DataArray, ndarray, list)
        The specification of the toroidal, angle-like Boozer coordinate.
        1D assumes dimension "tor", 2D assumes ("pol", "tor"), 3D assumes ("rad", "pol", "tor").
    state : State
        The gvec.State object to create the grid for. Used to perform the Boozer transform.
    radial_derivative : bool, default True
        Whether to compute the radial derivatives of the `LA` and `NU_B` variables, at fixed GVEC angles
        $(\\vartheta(\\rho_i,\\vartheta_{B,j},\\zeta_{B,k}),\\zeta(\\rho_i,\\vartheta_{B,j},\\zeta_{B,k}))$.
        Computes boozer transform at additional radial points $\\rho-\\epsilon$, and uses a first order Finite Difference for the derivatives.
    epsilon_FD : float, optional
        The offset in rho used for the Finite Difference computation of the radial derivatives, default ``1e-8``.
    boozer_kwargs : dict, optional
        Additional keyword arguments to pass to the ``get_boozer`` method of the ``state`` object.
        These can be used to specify the Boozer transform parameters. For example the maximum mode number factor ``MNfactor=3``.

    Returns
    -------
    xr.Dataset
    """
    match rho:
        case str() if rho == "int":
            intp = [state.get_integration_points(q) for q in ["X1", "X2", "LA"]]
            if any([not np.allclose(intp[0][j], intp[i][j]) for i in (1, 2) for j in (0, 1)]):
                raise ValueError("Integration points for rho do not align for X1, X2 and LA.")
            rho = ("rad", intp[0][0])
        case xr.DataArray():
            rho = rho
        case np.ndarray() | Sequence():
            rho = np.asarray(rho)
            if rho.ndim != 1:
                raise ValueError(f"rho can only be 1D, but is {rho.ndim}D.")
            rho = ("rad", rho)
        case int():
            rho = ("rad", np.linspace(0, 1, rho))
        case float():
            rho = ("rad", np.array([rho]))
        case _:
            raise ValueError(f"Could not parse rho, got {rho}.")
    match theta_B:
        case xr.DataArray():
            theta_B = theta_B
        case np.ndarray() | Sequence():
            theta_B = np.asarray(theta_B)
            if theta_B.ndim == 1:
                theta_B = ("pol", theta_B)
            elif theta_B.ndim == 2:
                theta_B = (("pol", "tor"), theta_B)
            elif theta_B.ndim == 3:
                theta_B = (("rad", "pol", "tor"), theta_B)
            else:
                raise ValueError(f"theta_B can only be 1D, 2D, 3D, not {theta_B.ndim}D")
        case int():
            theta_B = ("pol", np.linspace(0, 2 * np.pi, theta_B, endpoint=False))
        case float():
            theta_B = ("pol", np.array([theta_B]))
        case _:
            raise ValueError(f"Could not parse theta_B, got {theta_B}.")
    match zeta_B:
        case xr.DataArray():
            zeta_B = zeta_B
        case np.ndarray() | Sequence():
            zeta_B = np.asarray(zeta_B)
            if zeta_B.ndim == 1:
                zeta_B = ("tor", zeta_B)
            elif zeta_B.ndim == 2:
                zeta_B = (("pol", "tor"), zeta_B)
            elif zeta_B.ndim == 3:
                zeta_B = (("rad", "pol", "tor"), zeta_B)
            else:
                raise ValueError(f"zeta_B can only be 1D, 2D, 3D, not {zeta_B.ndim}D")
        case float():
            zeta_B = ("tor", np.array([zeta_B]))
        case int():
            zeta_B = (
                "tor",
                np.linspace(0, 2 * np.pi / state.nfp, zeta_B, endpoint=False),
            )
        case _:
            raise ValueError(f"Could not parse zeta_B, got {zeta_B}.")

    ds = xr.Dataset(
        coords=dict(
            rho=rho,
        ),
        data_vars=dict(
            theta_B=theta_B,
            zeta_B=zeta_B,
        ),
    )
    if ds.rho.size == 0:
        raise ValueError("rho cannot be empty.")

    # --- detect extrapolation to axis --- #
    # cannot perform the boozer transform at rho=0.0 (needs a flux surface)
    # 1) remove rho=0.0 from the dataset 'ds'
    # 2) compute a Boozer transform (separately) away from the axis
    # 3) extrapolate zeta, theta, LA, NU_B to the axis
    # 4) concatenate the extrapolated values again after the Boozer transform for the other radial points
    if ds.rho[0] == 0.0 and 0.0 not in ds.rho[1:]:
        extrapolate = True
        ds = ds.isel(rad=slice(1, None))
    elif 0.0 in ds.rho:
        raise ValueError(
            f"Automatic extrapolation is only supported for rho=0.0 at the first radial point, but got rho=0.0 at index {np.where(ds.rho == 0.0)[0]}."
        )
    else:
        extrapolate = False

    # special case: only rho=0.0 requested, remaining dataset is empty
    if ds.rho.size:
        # === Find the logical coordinates of the Boozer grid === #
        # first perform the boozer transform on the target surfaces
        # get_boozer_angles expects a list of (theta_B, zeta_B) coordinates
        # - broadcast such that theta_B, zeta_B are both (pol, tor) and stack
        # - unstack the result again
        # if theta_B or zeta_B are 3D, we need to do this on each surface individually and stitch it together
        sfl_boozer = state.get_boozer(ds.rho, **boozer_kwargs)
        if "rad" in ds.theta_B.dims or "rad" in ds.zeta_B.dims:  # 3D
            theta = []
            zeta = []
            for rad, rho in enumerate(ds.rho):
                dsr = ds.isel(rad=rad)
                stacked = dsr[["theta_B", "zeta_B"]]
                stacked = stacked.broadcast_like(stacked).stack(tz=("pol", "tor"))
                tz_B = np.stack([stacked.theta_B, stacked.zeta_B], axis=0)
                tz = state.get_boozer_angles(sfl_boozer, tz_B, rad)
                stacked["theta"] = ("tz", tz[0, :])
                stacked["zeta"] = ("tz", tz[1, :])
                theta.append(stacked["theta"].unstack("tz"))
                zeta.append(stacked["zeta"].unstack("tz"))
            ds["theta"] = xr.concat(theta, dim="rad")
            ds["zeta"] = xr.concat(zeta, dim="rad")

        else:  # 2D
            stacked = ds[["theta_B", "zeta_B"]].stack(tz=("pol", "tor"))
            tz_B = np.stack([stacked.theta_B, stacked.zeta_B], axis=0)
            tz = state.get_boozer_angles(sfl_boozer, tz_B)
            stacked["theta"] = (("tz", "rad"), tz[0, :, :])
            stacked["zeta"] = (("tz", "rad"), tz[1, :, :])
            ds["theta"] = stacked["theta"].unstack("tz")
            ds["zeta"] = stacked["zeta"].unstack("tz")

        if radial_derivative:
            # as the radial derivatives must be at a fixed (theta,zeta) position for each flux surface,
            # we have to evaluate LA and NU_B at these same positions, in order compute the derivative with FD
            ds_eps = ds.copy()
            sfl_boozer_eps = state.get_boozer(ds.rho - epsilon_FD, **boozer_kwargs)
            ds_eps = add_Boozer_LA_NU(ds_eps, state, sfl_boozer_eps)

        ds = add_Boozer_LA_NU(ds, state, sfl_boozer)

        # === Add radial derivative, computed with FD: === #
        if radial_derivative:
            for var in ["LA", "NU_B"]:
                name = ds[var].attrs["long_name"]
                symbol = ds[var].attrs["symbol"]
                for deriv, source in zip(["r", "rt", "rz"], [var, f"d{var}_dt", f"d{var}_dz"]):
                    # Compute the derivative
                    value = (ds[source].values - ds_eps[source].values) / epsilon_FD
                    # Write to dataset
                    ds[f"d{var}_d{deriv}"] = (
                        ("rad", "pol", "tor"),
                        np.stack(value).reshape(ds.rad.size, ds.pol.size, ds.tor.size),
                        {
                            "long_name": derivative_name_smart(name, deriv),
                            "symbol": latex_partial_smart(symbol, deriv),
                        },
                    )

    # === Extrapolate to axis === #
    # 1) calls evaluate_on_axis -> evaluate_sfl -> EvaluationsBoozer with rho > 0 values for extrapolation
    # 2) concatenate the extrapolated values with the original dataset, and fix the indices and coordinates
    if extrapolate:
        ds_on_axis = evaluate_on_axis(
            state,
            theta=ds.theta_B,
            zeta=ds.zeta_B,
            sfl="boozer",
            radial_derivative=radial_derivative,
            epsilon_FD=epsilon_FD,
            **boozer_kwargs,
        )
        # special case: only rho=0.0 requested, 'ds' is empty, no Boozer transform was performed yet
        if ds.rho.size:
            q_radial = [q for q in ds.data_vars if "rad" in ds[q].dims]
            q_nonradial = [q for q in ds.data_vars if "rad" not in ds[q].dims]
            ds_merged = xr.concat([ds_on_axis, ds[q_radial]], dim="rad").drop_indexes("zeta_B")
            for q in q_nonradial:
                ds_merged[q] = ds[q]
            ds = ds_merged
        else:
            ds = (
                ds_on_axis.reset_coords("rho")
                .expand_dims("rad")
                .set_coords("rho")
                .drop_indexes(["theta_B", "zeta_B"])
            )

    # === Metadata === #
    ds.rho.attrs["long_name"] = "Logical radial coordinate"
    ds.rho.attrs["symbol"] = r"\rho"
    ds.theta_B.attrs["long_name"] = "Boozer straight-fieldline poloidal angle"
    ds.theta_B.attrs["symbol"] = r"\theta_B"
    ds.zeta_B.attrs["long_name"] = "Boozer toroidal angle"
    ds.zeta_B.attrs["symbol"] = r"\zeta_B"
    ds.theta.attrs["long_name"] = "Logical poloidal angle"
    ds.theta.attrs["symbol"] = r"\theta"
    ds.zeta.attrs["long_name"] = "Logical toroidal angle"
    ds.zeta.attrs["symbol"] = r"\zeta"

    # === Indices === #
    # setting them earlier causes issues with the stacking / unstacking
    ds = ds.set_xindex("rho")
    if "pol" in ds:
        ds = ds.drop_vars("pol")
    if "tor" in ds:
        ds = ds.drop_vars("tor")

    if ds.theta_B.dims == ("pol",):
        ds = ds.set_coords("theta_B").set_xindex("theta_B")
    if ds.zeta_B.dims == ("tor",):
        ds = ds.set_coords("zeta_B").set_xindex("zeta_B")

    return ds


def EvaluationsPEST(
    rho: Literal["int"] | CoordinateSpec,
    theta_P: CoordinateSpec,
    zeta: CoordinateSpec,
    state,
):
    """Create an Evaluations dataset with a grid in PEST coordinates.

    PEST coordinates are straight-fieldline coordinates with both the radial and toroidal coordinate being identical to their logical coordinates,
    i.e. rho_P = rho and zeta_P = zeta. Note that for GVEC the toroidal coordinate is not necessarily the cylindrical angle.

    This factory function generates a mesh in logical coordinates (rho, theta, zeta) based on a grid in PEST coordinates.
    The grid has dimensions ("rad", "pol", "tor"), corresponding to the radial, poloidal, and toroidal directions.

    If a 2D or 3D array for theta_P or zeta is passed, the corresponding coordinate for the poloidal/toroidal dimension
    needs to be set manually afterwards (e.g. `ev["alpha"] = ("pol", values)` and `ev = ev.set_coords("alpha").set_xindex("alpha")`).

    Parameters
    ----------
    rho : "int" | int | float | 1D array (DataArray, ndarray, list)
        The specification of the radial, radius-like coordinate. "int" will use the integration points from the state object.
    theta_P : int | float | 1D, 2D or 3D array (DataArray, ndarray, list)
        The specification of the poloidal, angle-like PEST coordinate.
        1D assumes dimension "pol", 2D assumes ("pol", "tor"), 3D assumes ("rad", "pol", "tor").
    zeta : int | float | 1D, 2D or 3D array (DataArray, ndarray, list)
        The specification of the toroidal, angle-like logical coordinate.
        1D assumes dimension "tor", 2D assumes ("pol", "tor"), 3D assumes ("rad", "pol", "tor").
    state : State
        The gvec.State object to create the grid for. Used to perform the PEST transform.
    """
    match rho:
        case str() if rho == "int":
            intp = [state.get_integration_points(q) for q in ["X1", "X2", "LA"]]
            if any([not np.allclose(intp[0][j], intp[i][j]) for i in (1, 2) for j in (0, 1)]):
                raise ValueError("Integration points for rho do not align for X1, X2 and LA.")
            rho = ("rad", intp[0][0])
        case xr.DataArray():
            rho = rho
        case np.ndarray() | Sequence():
            rho = np.asarray(rho)
            if rho.ndim != 1:
                raise ValueError(f"rho can only be 1D, but is {rho.ndim}D.")
            rho = ("rad", rho)
        case int():
            rho = ("rad", np.linspace(0, 1, rho))
        case float():
            rho = ("rad", np.array([rho]))
        case _:
            raise ValueError(f"Could not parse rho, got {rho}.")
    match theta_P:
        case xr.DataArray():
            theta_P = theta_P
        case np.ndarray() | Sequence():
            theta_P = np.asarray(theta_P)
            if theta_P.ndim == 1:
                theta_P = ("pol", theta_P)
            elif theta_P.ndim == 2:
                theta_P = (("pol", "tor"), theta_P)
            elif theta_P.ndim == 3:
                theta_P = (("rad", "pol", "tor"), theta_P)
            else:
                raise ValueError(f"theta_P can only be 1D, 2D, 3D, not {theta_P.ndim}D")
        case int():
            theta_P = ("pol", np.linspace(0, 2 * np.pi, theta_P, endpoint=False))
        case float():
            theta_P = ("pol", np.array([theta_P]))
        case _:
            raise ValueError(f"Could not parse theta_P, got {theta_P}.")
    match zeta:
        case xr.DataArray():
            pass
        case np.ndarray() | Sequence():
            zeta = np.asarray(zeta)
            if zeta.ndim == 1:
                zeta = ("tor", zeta)
            elif zeta.ndim == 2:
                zeta = (("pol", "tor"), zeta)
            elif zeta.ndim == 3:
                zeta = (("rad", "pol", "tor"), zeta)
            else:
                raise ValueError(f"zeta can only be 1D, 2D, 3D, not {zeta.ndim}D")
        case float():
            zeta = ("tor", np.array([zeta]))
        case int():
            zeta = (
                "tor",
                np.linspace(0, 2 * np.pi / state.nfp, zeta, endpoint=False),
            )
        case _:
            raise ValueError(f"Could not parse zeta_B, got {zeta}.")

    ds = xr.Dataset(
        coords=dict(
            rho=rho,
        ),
        data_vars=dict(
            theta_P=theta_P,
            zeta=zeta,
        ),
    )

    # === Find the logical coordinates of the PEST grid === #
    # get_pest_angles expects a list of (theta_P, zeta) coordinates
    # - broadcast such that theta_P, zeta are both (pol, tor) and stack
    # - unstack the result again
    # get_pest_angles can also handle a radial dependence in theta_P or zeta
    stacked = ds[["theta_P", "zeta"]]
    stacked = stacked.broadcast_like(stacked).stack(tz=("pol", "tor"))
    if "rad" in stacked.dims:
        stacked = stacked.transpose("tz", "rad")
    TZ = np.stack([stacked.theta_P, stacked.zeta], axis=0)  # shape (2, n) or (2, n, k)
    theta = state.get_pest_angles(ds.rho, TZ)  # shape (n, k)
    stacked["theta"] = (("tz", "rad"), theta)
    ds["theta"] = stacked.theta.unstack("tz")

    # === Metadata === #
    ds.rho.attrs["long_name"] = "Logical radial coordinate"
    ds.rho.attrs["symbol"] = r"\rho"
    ds.theta_P.attrs["long_name"] = "PEST-like straight-fieldline poloidal angle"
    ds.theta_P.attrs["symbol"] = r"\theta_P"
    ds.theta.attrs["long_name"] = "Logical poloidal angle"
    ds.theta.attrs["symbol"] = r"\theta"
    ds.zeta.attrs["long_name"] = "Logical toroidal angle"
    ds.zeta.attrs["symbol"] = r"\zeta"

    # === Indices === #
    # setting them earlier causes issues with the stacking / unstacking
    ds = ds.set_xindex("rho")
    ds = ds.drop_vars("pol")
    ds = ds.drop_vars("tor")

    if ds.theta_P.dims == ("pol",):
        ds = ds.set_coords("theta_P").set_xindex("theta_P")
    if ds.zeta.dims == ("tor",):
        ds = ds.set_coords("zeta").set_xindex("zeta")

    return ds


def add_Boozer_LA_NU(ds: xr.Dataset, state, sfl_boozer):
    """Add the LA and NU_B variables as computed by the boozer transform to the dataset.

    Helper function for EvaluationsBoozer and related methods.
    """
    # Flatten theta, zeta
    theta = ds.theta.transpose("rad", "pol", "tor").values.reshape(ds.rad.size, -1)
    zeta = ds.zeta.transpose("rad", "pol", "tor").values.reshape(ds.rad.size, -1)

    outputs_la = []
    outputs_nu = []
    for r, rho in enumerate(ds.rho.data):
        thetazeta = np.stack([theta[r, :], zeta[r, :]], axis=0)
        outputs_la.append(state.evaluate_boozer_list_tz_all(sfl_boozer, "LA", [r], thetazeta))
        outputs_nu.append(state.evaluate_boozer_list_tz_all(sfl_boozer, "NU", [r], thetazeta))

    # Write LA/NU to dataset
    for deriv, value in zip(["", "t", "z", "tt", "tz", "zz"], zip(*outputs_la)):
        if deriv == "":
            var = "LA"
            long_name = "Straight field line potential"
            symbol = r"\lambda"
        else:
            var = f"dLA_d{deriv}"
            long_name = derivative_name_smart("Straight field line potential", deriv)
            symbol = latex_partial_smart(r"\lambda", deriv)
        value = np.stack(value).reshape(ds.rad.size, ds.pol.size, ds.tor.size)
        ds[var] = (
            ("rad", "pol", "tor"),
            value,
            dict(long_name=long_name, symbol=symbol),
        )
    for deriv, value in zip(["", "t", "z", "tt", "tz", "zz"], zip(*outputs_nu)):
        if deriv == "":
            var = "NU_B"
            long_name = "Boozer angular potential"
            symbol = r"\nu_B"
        else:
            var = f"dNU_B_d{deriv}"
            long_name = derivative_name_smart("Boozer angular potential", deriv)
            symbol = latex_partial_smart(r"\nu_B", deriv)
        value = np.stack(value).reshape(ds.rad.size, ds.pol.size, ds.tor.size)
        ds[var] = (
            ("rad", "pol", "tor"),
            value,
            dict(long_name=long_name, symbol=symbol),
        )
    return ds


# === evaluate functions === #


def evaluate(
    state,
    *quantities: str,
    rho: Literal["int"] | CoordinateSpec | None = "int",
    theta: Literal["int"] | CoordinateSpec | None = "int",
    zeta: Literal["int"] | CoordinateSpec | None = "int",
    extrapolate: bool = True,
) -> xr.Dataset:
    r"""
    Evaluate the specified quantities on a grid in logical coordinates (rho, theta, zeta).
    This function creates an xarray Dataset with a specified grid and evaluates the desired
    quantities and recursively determined prerequisites on that grid.

    Values at ``rho=0.0`` are quadratically extrapolated from the values at ``rho~1e-4`` using ``evaluate_on_axis``.

    Parameters
    ----------
    state : State
        The gvec.State object to evaluate the quantities for.
    *quantities : str
        The names of (registered) quantities to evaluate, e.g. ``"pos"``, ``"B"``, ``"mod_B"``.

        See the :ref:`default table of available quantities <table-of-quantities>`
        or call ``table_of_quantities`` to see all options.
    rho : "int" | int | float | 1D array | None, default: "int"
        The specification of the radial, radius-like coordinate ($\rho$), defined in the interval $[0, 1]$.
        It can be specified as:

        - The literal string ``"int"`` to use the integration points from the state object.
        - An integer number of points (e.g. ``rho=10``) to create a uniform grid (offset at the magnetic axis).
        - A float value (e.g. ``rho=0.5``) to evaluate at a single point.
        - A 1D array-like (list, numpy.ndarray) of values.
        - An xarray.DataArray containing at least the required dimension ``rad`` respectively.
        - ``None`` to omit this dimension and coordinate.
    theta : "int" | int | float | 1D array | None, default: "int"
        The specification of the poloidal, angle-like coordinate ($\vartheta$), defined in the interval $[0, 2\pi)$.
        It can be specified as:

        - The literal string ``"int"`` to use the integration points from the state object.
        - An integer number of points (e.g. ``theta=10``) to create a uniform grid.
        - A float value (e.g. ``theta=0.5``) to evaluate at a single point.
        - A 1D array-like (list, numpy.ndarray) of values.
        - An xarray.DataArray containing at least the required dimension ``pol`` respectively.
        - ``None`` to omit this dimension and coordinate.
    zeta : "int" | int | float | 1D array | None, default: "int"
        The specification of the toroidal, angle-like coordinate ($\zeta$), defined in the interval $[0, 2\pi)$.
        It can be specified as:

        - The literal string ``"int"`` to use the integration points from the state object (distributed on a single field-period).
        - An integer number of points (e.g. ``zeta=10``) to create a uniform grid (on a single field-period).
        - A float value (e.g. ``zeta=0.5``) to evaluate at a single point.
        - A 1D array-like (list, numpy.ndarray) of values.
        - An xarray.DataArray containing at least the required dimension ``tor`` respectively.
        - ``None`` to omit this dimension and coordinate.
    extrapolate: bool, default: True
        When ``True``, values close to the ``rho=0`` coordinate singularity are extrapolated quadratically.

    Returns
    -------
    xarray.Dataset
        An xarray Dataset containing the evaluated quantities and prerequisites on the specified grid.

        The returned Dataset has dimensions ``("rad", "pol", "tor")`` corresponding to the radial, poloidal, and toroidal directions,
        with respective coordinates ``rho(rad)``, ``theta(pol)``, and ``zeta(tor)``.

    See Also
    --------
    gvec.core.compute.evaluate: this function as a standalone function.
    gvec.core.state.State.evaluate: this function as a method of gvec.State.
    gvec.core.compute.compute: compute quantities and add them to an existing dataset.
    gvec.core.compute.evaluate_sfl: evaluate quantities on a grid in straight-fieldline coordinates.
    """
    from gvec.core.state import State

    if not isinstance(state, State):
        raise TypeError(f"Expected a gvec.State object, got {type(state)}.")
    ev = Evaluations(rho, theta, zeta, state)
    compute(ev, *quantities, state=state)
    # --- extrapolate to axis if needed --- #
    # compute is incorrect at rho=0.0 as Jac=0.0 causes all kinds of issues there.
    # recompute all quantities away from the axis, extrapolate towards the axis and overwrite the wrong values
    if extrapolate and "rho" in ev and 0.0 in ev.rho:
        ev_axis = evaluate_on_axis(state, *quantities, theta=theta, zeta=zeta)
        for q in ev.data_vars:
            if "rad" in ev[q].dims:
                ev[q].loc[dict(rho=0.0)] = ev_axis[q]
    return ev


def evaluate_sfl(
    state,
    *quantities: str,
    rho: CoordinateSpec | Literal["int"],
    theta: CoordinateSpec,
    zeta: CoordinateSpec,
    sfl: Literal["boozer", "pest"],
    extrapolate: bool = True,
    **boozer_kwargs,
) -> xr.Dataset:
    r"""
    Evaluate the specified quantities on a grid in straight-fieldline coordinates (Boozer or PEST).
    This function creates an xarray Dataset with a specified grid and evaluates the desired
    quantities and recursively determined prerequisites on that grid.

    Values at ``rho=0.0`` are quadratically extrapolated from the values at ``rho~1e-4`` using ``evaluate_on_axis``.
    For ``sfl="boozer"``, the boozer transform itself is also extrapolated to the axis.

    Parameters
    ----------
    state : State
        The gvec.State object to evaluate the quantities for.
    *quantities : str
        The names of (registered) quantities to evaluate, e.g. ``"pos"``, ``"B"``, ``"mod_B"``.

        See the :ref:`default table of available quantities <table-of-quantities>`
        or call ``table_of_quantities`` to see all options.
    rho : "int" | int | float | 1D array
        The specification of the radial, radius-like coordinate ($\rho$), defined in the interval $[0, 1]$.
        It can be specified as:

        - The literal string ``"int"`` to use the integration points from the state object.
        - An integer number of points (e.g. ``rho=10``) to create a uniform grid.
        - A float value (e.g. ``rho=0.5``) to evaluate at a single point.
        - A 1D array-like (list, numpy.ndarray) of values.
        - An xarray.DataArray containing at least the dimension ``rad``.
    theta : int | float | 1D, 2D or 3D array
        The specification of the poloidal, angle-like coordinate ($\vartheta$, $\vartheta_P$ or $\vartheta_B$), defined in the interval $[0, 2\pi)$.
        It can be specified as:

        - An integer number of points (e.g. ``theta=10``) to create a uniform grid.
        - A float value (e.g. ``theta=0.5``) to evaluate at a single point.
        - A 1D array-like (list, numpy.ndarray) of values.
        - A 2D array-like with assumed dimensions (pol, tor).
        - A 3D array-like with assumed dimensions (rad, pol, tor).
        - An xarray.DataArray containing at least the dimension ``pol``.
    zeta : int | float | 1D, 2D or 3D array
        The specification of the toroidal, angle-like coordinate ($\zeta$ or $\zeta_B$), defined in the interval $[0, 2\pi)$.
        For equidistant grids, the grid will only cover one field period (i.e. $[0, 2\pi/N_{FP})$).
        It can be specified as:

        - An integer number of points (e.g. ``zeta=10``) to create a uniform grid (on a single field-period).
        - A float value (e.g. ``zeta=0.5``) to evaluate at a single point.
        - A 1D array-like (list, numpy.ndarray) of values.
        - A 2D array-like with assumed dimensions (pol, tor).
        - A 3D array-like with assumed dimensions (rad, pol, tor).
        - An xarray.DataArray containing at least the dimension ``tor``.
    sfl : "boozer" | "pest"
        The type of straight-fieldline coordinates to use for the grid.
    extrapolate: bool, default: True
        When ``True``, values close to the ``rho=0`` coordinate singularity are extrapolated quadratically.
    boozer_kwargs : optional
        Additional keyword arguments to pass to the ``get_boozer`` method of the ``state`` object.
        These can be used to specify the Boozer transform parameters.
        For example the maximum mode number factor ``MNfactor=3``.

    Returns
    -------
    xarray.Dataset
        An xarray Dataset containing the evaluated quantities and prerequisites on the specified grid.

        The returned Dataset has (at least) dimensions ``("rad", "pol", "tor")`` corresponding to the radial, poloidal, and toroidal directions.
        With 1D or equidistant coordinates, the respective coordinates are ``rho(rad)``, ``theta_P(pol)`` or ``theta_B(pol)``, and ``zeta(tor)`` or ``zeta_B(tor)``.
        The logical coordinates are then normal data variables of more dimensions in the dataset.

    See Also
    --------
    gvec.core.compute.evaluate_sfl: this function as a standalone function.
    gvec.core.state.State.evaluate_sfl: this function as a method of gvec.State.
    gvec.core.compute.compute: compute quantities and add them to an existing dataset.
    gvec.core.compute.evaluate: evaluate quantities on a grid in logical coordinates.
    """
    from gvec.core.state import State

    if not isinstance(state, State):
        raise TypeError(f"Expected a gvec.State object, got {type(state)}.")
    if sfl.lower() == "boozer":
        ev = EvaluationsBoozer(rho, theta, zeta, state, **boozer_kwargs)
    elif sfl.lower() == "pest":
        ev = EvaluationsPEST(rho, theta, zeta, state)
    else:
        raise ValueError(f"Unsupported SFL type {sfl}. Expected 'boozer' or 'pest'.")
    compute(ev, *quantities, state=state)
    # --- extrapolate to axis if needed --- #
    # compute is incorrect at rho=0.0 as Jac=0.0 causes all kinds of issues there.
    # recompute all quantities away from the axis, extrapolate towards the axis and overwrite the wrong values
    if extrapolate and "rho" in ev and 0.0 in ev.rho:
        ev_axis = evaluate_on_axis(
            state, *quantities, theta=theta, zeta=zeta, sfl=sfl, **boozer_kwargs
        )
        for q in ev.data_vars:
            if "rad" in ev[q].dims:
                ev[q].loc[dict(rho=0.0)] = ev_axis[q]
    return ev


def evaluate_on_axis(
    state,
    *quantities: str,
    theta: CoordinateSpec | Literal["int"],
    zeta: CoordinateSpec | Literal["int"],
    sfl: None | Literal["boozer", "pest"] = None,
    **boozer_kwargs,
) -> xr.Dataset:
    """
    Evaluate the values of the specified quantities on the magnetic axis using quadratic extrapolation from off-axis evaluations at ``rho=[1.1e-4, 2.2e-4, 3.3e-4]``.
    """
    rhos = [1 * EXTRAPOLATE_RHO, 2 * EXTRAPOLATE_RHO, 3 * EXTRAPOLATE_RHO]

    if not sfl:
        ev = state.evaluate(
            *quantities,
            rho=rhos,
            theta=theta,
            zeta=zeta,
        )
    else:
        ev = state.evaluate_sfl(
            *quantities,
            rho=rhos,
            theta=theta,
            zeta=zeta,
            sfl=sfl,
            **boozer_kwargs,
        )

    r1 = ev.isel(rad=0)
    r2 = ev.isel(rad=1)
    r3 = ev.isel(rad=2)
    on_axis = 3 * (r1 - r2) + r3
    on_axis.rho[...] = 0.0
    return on_axis


# === Fourier Transform === #


def ev2ft(ev, quiet=False):
    m, n = None, None
    data = {}

    if "N_FP" not in ev.data_vars and not quiet:
        logger.warning("recommended quantity 'N_FP' not found in the provided dataset")

    for var in ev.data_vars:
        if ev[var].dims == ():  # scalar
            data[var] = ((), ev[var].data.item(), ev[var].attrs)

        elif ev[var].dims == ("rad",):  # profile
            data[var] = ("rad", ev[var].data, ev[var].attrs)

        elif {"pol", "tor"} <= set(ev[var].dims) <= {"rad", "pol", "tor"}:
            if "rad" in ev[var].dims:
                vft = []
                for r in ev.rad:
                    vft.append(
                        gvec.fourier.fft2d(ev[var].sel(rad=r).transpose("pol", "tor").data)
                    )
                vcos, vsin = map(np.array, zip(*vft))
                dims = ("rad", "m", "n")
            else:
                vcos, vsin = gvec.fourier.fft2d(ev[var].transpose("pol", "tor").data)
                dims = ("m", "n")

            if m is None:
                m, n = gvec.fourier.fft2d_modes(
                    vcos.shape[-2] - 1, vcos.shape[-1] // 2, grid=False
                )

            attrs = {k: v for k, v in ev[var].attrs.items() if k not in {"long_name", "symbol"}}
            data[f"{var}_mnc"] = (
                dims,
                vcos,
                dict(
                    long_name=f"{ev[var].attrs['long_name']}, cosine coefficients",
                    symbol=f"{{{ev[var].attrs['symbol']}}}_{{mn}}^c",
                )
                | attrs,
            )
            data[f"{var}_mns"] = (
                dims,
                vsin,
                dict(
                    long_name=f"{ev[var].attrs['long_name']}, sine coefficients",
                    symbol=f"{{{ev[var].attrs['symbol']}}}_{{mn}}^s",
                )
                | attrs,
            )

        elif "xyz" in ev[var].dims and not quiet:
            logger.info(f"skipping quantity '{var}' with cartesian components")

        elif not quiet:
            logger.info(f"skipping quantity '{var}' with dims {ev[var].dims}")

    if "rad" in ev.dims:
        coords = dict(rho=("rad", ev.rho.data, ev.rho.attrs))
    else:
        data["rho"] = ((), ev.rho.item(), ev.rho.attrs)
        coords = {}
    coords |= dict(
        m=(
            "m",
            m if m is not None else [],
            dict(long_name="poloidal mode number", symbol="m"),
        ),
        n=(
            "n",
            n if n is not None else [],
            dict(long_name="toroidal mode number", symbol="n"),
        ),
    )

    ft = xr.Dataset(data, coords=coords)
    if "rad" in ev.dims:
        ft = ft.set_xindex("rho")
    ft.attrs["fourier series"] = (
        "Assumes a fourier series of the form 'v(r, θ, ζ) = Σ v^c_mn(r) cos(m θ - n N_FP ζ) + v^s_mn(r) sin(m θ - n N_FP ζ)'"
    )
    return ft


def ft_autoremove(ft: xr.Dataset, drop=False, **tol_kwargs):
    """autoremove variables which are always close to zero (e.g. due to stellarator symmetry)"""
    selected = []
    for var in ft.data_vars:
        if set(ft[var].dims) >= {"m", "n"} and np.allclose(ft[var].data, 0, **tol_kwargs):
            if not drop:
                ft[var] = ((), 0, ft[var].attrs)
            continue
        selected.append(var)
    if drop:
        return ft[selected]
    else:
        return ft
