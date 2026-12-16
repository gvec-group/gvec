# Copyright (c) 2025 GVEC Contributors, Max Planck Institute for Plasma Physics
# License: MIT
from collections.abc import Mapping
from logging import getLogger
from pathlib import Path
from typing import Literal
from warnings import warn

import numpy as np
import xarray as xr
from numpy.typing import ArrayLike
from scipy.constants import mu_0
from scipy.integrate import solve_ivp
from tqdm import tqdm

from gvec.core.compute import CoordinateSpec
from gvec.core.state import State
from gvec.lib import _biotsavart as _BS
from gvec.util import logging_setup

try:
    from joblib import Parallel, delayed, parallel_config

    has_joblib = True

    # wrapper to enable progressbar for parallel fieldline tracing
    class ProgressParallel(Parallel):
        def __init__(self, use_tqdm=True, total=None, *args, **kwargs):
            self._use_tqdm = use_tqdm
            self._total = total
            super().__init__(*args, **kwargs)

        def __call__(self, *args, **kwargs):
            with tqdm(disable=not self._use_tqdm, total=self._total) as self._pbar:
                return Parallel.__call__(self, *args, **kwargs)

        def print_progress(self):
            if self._total is None:
                self._pbar.total = self.n_dispatched_tasks
            self._pbar.n = self.n_completed_tasks
            self._pbar.refresh()

except ImportError:
    has_joblib = False


def _stack_for_BiotSavart(ds: xr.Dataset | xr.DataArray):
    if "points" in ds.dims:
        return ds
    else:
        stack_dims = [dim for dim in ds.dims if dim != "xyz"]
        ds = ds.stack(points=stack_dims)
        return ds


def _pos2dataarray(pos: ArrayLike):
    """Check if pos has the proper size and stack it if it originates from an ev dataset.

    Parameters
    ----------
    pos : ArrayLike
        Position array in xyz.

    Returns
    -------
    pos: xr.DataArray, stacked: bool
        pos-array and flag to indicate that it has been stacked

    Raises
    ------
    ValueError
        If the shape of the array is not as expected.
    """
    stacked = False
    if not isinstance(pos, xr.DataArray):
        pos = _pos_atleast_2D(pos)
        pos = xr.DataArray(
            pos,
            dims=("xyz", "points"),
            coords={"xyz": ("xyz", ["x", "y", "z"])},
            attrs=dict(long_name="position vector", symbol=r"\mathbf{x}"),
        )
    else:
        pos = _stack_for_BiotSavart(pos)
        stacked = True

    if (pos.ndim > 2) or (pos.shape[0] != 3):
        raise ValueError(
            f"pos.ndim > 2! Expected array of shape (3,n_positions), but got shape {pos.shape}."
        )

    return pos, stacked


def _unstack_BS_ds(ds):
    ds = ds.unstack("points")
    for dimname, actual_dimname in zip(["rho", "theta", "zeta"], ["rad", "pol", "tor"]):
        if dimname in ds.dims:
            ds = ds.rename_dims({dimname: actual_dimname})
    return ds


def _pos_atleast_2D(pos):
    """Reshape position vector of shape (3,) to (3,1)"""
    pos = np.asanyarray(pos)  # similar to np.atleast_2d, transform pos into a numpy array
    if pos.ndim == 1:
        pos = pos.reshape(-1, 1)
    return pos


def _biot_savart_sums(
    nodes: np.ndarray, dl: np.ndarray, offsets: np.ndarray, pos: np.ndarray, quantity: str
):
    """Magnetic field (quantity "B") or vector potential (quantity "A") at positions pos
    (3, n_positions) of each coil's current elements dl (3, n_nodes) at nodes (3, n_nodes); the
    nodes offsets[i]:offsets[i+1] belong to coil i. Shape (3, n_positions, n_coils)."""
    out = np.zeros((3, pos.shape[1], len(offsets) - 1), order="F")
    args = dict(
        n_positions=pos.shape[1],
        xyz=pos,
        n_coils=len(offsets) - 1,
        offsets=offsets,
        n_nodes=nodes.shape[1],
        nodes=nodes,
        dl=dl,
    )
    if quantity == "B":
        _BS.biotsavart_quadrature(**args, b=out)
    else:
        _BS.biotsavart_vectorpotential_quadrature(**args, a=out)
    return out


class _SpectralQuadrature:
    """Biot-Savart sums of coils with quadrature="spectral".

    Coil c is resampled to n equispaced nodes of its trigonometric interpolant and summed with
    the trapezoidal rule, which converges exponentially in n. A call sums each coil with two
    consecutive node counts of its list (each about 1.3 times the one before) and returns the
    sums with the larger counts. Where the two sums differ by more than tol times the coil's
    largest magnitude at the evaluation positions, the coil moves one count up and is summed
    again. The counts carry over to the next call. A coil moves one count down for the next
    call when the difference is below 1e-6 tol: the error then drops by orders of magnitude per
    count, so the smaller pair still meets tol.
    """

    n_block = 2**20  # largest (positions x coils) per block of positions
    tol_min = 1e3 * np.finfo(float).eps  # rounding level of the sums

    def __init__(self, coils: list):
        self.coils = coils
        self.tol = np.array([max(coil.tol, self.tol_min) for coil in coils])
        # node counts of each coil, padded with the last one
        n = max(len(coil._node_counts) for coil in coils)
        self.ladder = np.array(
            [c._node_counts + c._node_counts[-1:] * (n - len(c._node_counts)) for c in coils]
        )
        self.n_counts = np.array([len(coil._node_counts) for coil in coils])
        # quantity -> index of the larger node count of each coil
        self.index = {"B": np.ones(len(coils), dtype=int), "A": np.ones(len(coils), dtype=int)}
        # node counts -> nodes, current elements and offsets of the coils
        self._nodes = {}
        # node count of each coil in the result of the last call
        self.n_nodes = None

    def __call__(self, pos: np.ndarray, quantity: str = "B"):
        pos = np.asfortranarray(pos, dtype=float)
        step = max(1, self.n_block // len(self.coils))
        blocks = [
            self._block(pos[:, a : a + step], quantity) for a in range(0, pos.shape[1], step)
        ]
        return np.concatenate(blocks, axis=1) if blocks else np.zeros(pos.shape)

    def _sums(self, counts: np.ndarray, coils: np.ndarray, pos: np.ndarray, quantity: str):
        """Sums of the coils with indices `coils` and the given node counts, shape
        (3, n_positions, len(coils))."""
        key = (counts.tobytes(), coils.tobytes())
        if key not in self._nodes:
            if len(self._nodes) > 16:
                self._nodes.clear()
            parts = [self.coils[c]._resample(n) for c, n in zip(coils, counts)]
            dl = [
                dx * (float(self.coils[c].prefactor) / n)
                for c, n, (_, dx) in zip(coils, counts, parts)
            ]
            self._nodes[key] = (
                np.asfortranarray(np.concatenate([x for x, _ in parts], axis=1)),
                np.asfortranarray(np.concatenate(dl, axis=1)),
                np.concatenate([[0], np.cumsum(counts)]),
            )
        return _biot_savart_sums(*self._nodes[key], pos, quantity)

    def _block(self, pos: np.ndarray, quantity: str):
        index = self.index[quantity]
        coils = np.arange(len(self.coils))
        lo = self._sums(self.ladder[coils, index - 1], coils, pos, quantity)
        hi = self._sums(self.ladder[coils, index], coils, pos, quantity)
        too_close = np.zeros(len(coils), dtype=bool)
        while True:
            change = np.sqrt(((hi - lo) ** 2).sum(axis=0)).max(axis=0)
            scale = np.sqrt((hi**2).sum(axis=0)).max(axis=0)
            grow = np.flatnonzero(change > self.tol * scale)
            too_close[grow[index[grow] + 1 == self.n_counts[grow]]] = True
            grow = grow[index[grow] + 1 < self.n_counts[grow]]
            if len(grow) == 0:
                break
            index[grow] += 1
            lo[:, :, grow] = hi[:, :, grow]
            hi[:, :, grow] = self._sums(self.ladder[grow, index[grow]], grow, pos, quantity)
        if too_close.any():
            warn(
                f"spectral coil quadrature: {too_close.sum()} coil(s) need more than "
                f"{self.ladder[too_close, -1].min()} nodes at the evaluation positions; "
                "the result there is less accurate than tol"
            )
        self.n_nodes = self.ladder[coils, index].tolist()
        index[(change <= 1e-6 * self.tol * scale) & (index > 1)] -= 1
        return hi.sum(axis=2)


class Coil:
    def __init__(
        self,
        coil_points: ArrayLike,
        coil_current: float,
        quadrature: Literal["segments", "spectral"] = "segments",
        tol: float = 1e-12,
    ):
        """Filament coil given by points on a closed curve.

        Parameters
        ----------
        coil_points : ArrayLike
            Discretization points of the coil in Cartesian coordinates. Expected shape is (3,n_points).
        coil_current : float
            Current flowing in the coil in [A].
        quadrature : {"segments", "spectral"}, optional
            Evaluation of the Biot-Savart integrals (field and vector potential).
            "segments" (default): exact integrals over the straight segments between consecutive
            points (second order in the segment length).
            "spectral": the points are taken as equispaced in the parameter of a smooth closed
            curve, and the integrals use the trapezoidal rule (exponential convergence) on
            equispaced nodes of the curve's trigonometric interpolant. The node count grows as
            evaluation positions get closer to the coil.
        tol : float, optional
            Accuracy of the spectral quadrature: the node count grows until the results with
            two consecutive counts differ by at most tol times the coil's largest magnitude at
            the evaluation positions; the result uses the larger count. Values below rounding
            level (about 2e-13) act as that level. Not used for segments.
        """
        if not isinstance(coil_points, xr.DataArray):
            coil_points = np.asanyarray(coil_points)
            coil_points = xr.DataArray(
                coil_points, dims=("xyz", "points"), coords={"xyz": ("xyz", ["x", "y", "z"])}
            )
        if (coil_points.ndim > 2) or (coil_points.shape[0] != 3):
            raise ValueError(
                f"Expected  coil_points of shape (3, n_points) but got {coil_points.shape}!"
            )
        self.coil_points = coil_points
        self.coil_current = coil_current
        self.n_points = self.coil_points.shape[1]
        self.e_vec = self.coil_points[:, 1:] - self.coil_points[:, :-1]
        self.L = self._mod_vector(self.e_vec)
        self.e_hat_vec = self.e_vec / self.L
        self.prefactor = self.coil_current * mu_0 / (4 * np.pi)
        delta = abs(self.coil_points.isel(points=0) - self.coil_points.isel(points=-1))
        if any(delta > 1e-12):
            raise ValueError(
                "First and last point of Coil is not the same! Please close the Coil."
            )
        if quadrature not in ("segments", "spectral"):
            raise ValueError(f"quadrature must be 'segments' or 'spectral', not {quadrature!r}")
        self.quadrature = quadrature
        self.tol = tol
        if quadrature == "spectral":
            n = self.n_points - 1
            self._spectrum = np.fft.fft(self.coil_points.values[:, :-1], axis=1) / n
            self._resampled = {}
            amp = np.abs(self._spectrum).max(axis=0)
            k = np.abs(np.fft.fftfreq(n, 1.0 / n))
            # node counts: from the fewest nodes that represent the coil to tol, by 1.3
            self._node_counts = [2 * int(k[amp > tol * amp.max()].max()) + 1]
            while len(self._node_counts) < 2 or self._node_counts[-1] < 2**17:
                self._node_counts.append(int(np.ceil(1.3 * self._node_counts[-1])))
            self._spectral = _SpectralQuadrature([self])

    def _resample(self, n_nodes: int):
        """Positions gamma(s_j) and derivatives dgamma/ds(s_j), shape (3, n_nodes), at
        s_j = j/n_nodes of the trigonometric interpolant of the coil points (modes above the
        Nyquist mode of either grid are dropped)."""
        if n_nodes not in self._resampled:
            n0 = self._spectrum.shape[1]
            k_max = (min(n0, n_nodes) - 1) // 2
            G = np.zeros((3, n_nodes), dtype=complex)
            G[:, : k_max + 1] = self._spectrum[:, : k_max + 1]
            if k_max > 0:
                G[:, -k_max:] = self._spectrum[:, -k_max:]
            k = np.fft.fftfreq(n_nodes, 1.0 / n_nodes)
            x = np.fft.ifft(G, axis=1).real * n_nodes
            dx = np.fft.ifft(2j * np.pi * k * G, axis=1).real * n_nodes
            self._resampled[n_nodes] = (np.asfortranarray(x), np.asfortranarray(dx))
        return self._resampled[n_nodes]

    @classmethod
    def from_simsopt(
        cls, coil, quadrature: Literal["segments", "spectral"] = "segments", tol: float = 1e-12
    ):
        """Initialize a gvec Coil from a simsopt Coil object.

        Parameters
        ----------
        coil : simsopt.field.coil.Coil
            simsopt coil object.
        quadrature : {"segments", "spectral"}, optional
            Biot-Savart quadrature, see Coil.
        tol : float, optional
            Accuracy of the spectral quadrature, see Coil.

        Returns
        -------
        Coil
            GVEC coil object.
        """
        points = coil.curve.gamma().T
        end = np.atleast_2d(points[:, 0]).T
        points = np.concatenate([points, end], axis=-1)
        return cls(points, coil.current.get_value(), quadrature, tol)

    def __call__(self, pos: ArrayLike):
        return self.eval_B(pos)

    def __repr__(self):
        return f"Coil(points={self.n_points}, current={self.coil_current:.2e} A)"

    def _mod_vector(self, xyz):
        return np.sqrt(xr.dot(xyz, xyz, dim="xyz"))

    def eval_B(self, pos: ArrayLike):
        """Evaluate the magnetic field due to currents flowing in the coil at given positions.

        Parameters
        ----------
        pos : ArrayLike
            Cartesian coordinates of the evaluation points with shape (3,n_positions).

        Returns
        -------
        xr.Dataset
            Dataset containing the magnetic field at the evaluation positions.
        """
        pos, stacked = _pos2dataarray(pos)

        n_positions = pos.shape[1]

        B = np.asfortranarray(np.zeros(pos.shape))

        if self.quadrature == "spectral":
            B = self._spectral(pos.values)
        else:
            _BS.biotsavart(
                n_positions=n_positions,
                xyz=np.asfortranarray(pos),
                n_points=self.n_points,
                coil_points=np.asfortranarray(self.coil_points),
                prefactor=self.prefactor,
                b=B,
            )

        ds = xr.Dataset(
            data_vars=dict(B=(("xyz", "points"), B)),
            coords={"xyz": ("xyz", ["x", "y", "z"])},
        )
        ds["pos"] = pos

        ds.B.attrs = dict(long_name="magnetic coil field", symbol=r"\mathbf{B}_C")

        if stacked:
            ds = _unstack_BS_ds(ds)

        return ds

    def eval_A(self, pos: ArrayLike):
        """Evaluate the vector potential due to currents flowing in the coil at given positions.

        Parameters
        ----------
        pos : ArrayLike
            Cartesian coordinates of the evaluation points with shape (3,n_positions).

        Returns
        -------
        xr.Dataset
            Dataset containing the vector potential at the evaluation positions.
        """
        pos, stacked = _pos2dataarray(pos)

        if (pos.ndim > 2) or (pos.shape[0] != 3):
            raise ValueError(
                f"pos.ndim > 2! Expected array of shape (3,n_positions), but got shape {pos.shape}."
            )

        n_positions = pos.shape[1]

        A = np.asfortranarray(np.zeros(pos.shape))

        if self.quadrature == "spectral":
            A = self._spectral(pos.values, "A")
        else:
            _BS.biotsavart_vectorpotential(
                n_positions=n_positions,
                xyz=np.asfortranarray(pos),
                n_points=self.n_points,
                n_segments=self.n_points - 1,
                coil_points=np.asfortranarray(self.coil_points),
                ehat=np.asfortranarray(self.e_hat_vec),
                l=np.asfortranarray(self.L),
                prefactor=self.prefactor,
                a=A,
            )

        ds = xr.Dataset(
            data_vars=dict(A=(("xyz", "points"), A)),
            coords={"xyz": ("xyz", ["x", "y", "z"])},
        )
        ds["pos"] = pos

        ds.A.attrs = dict(long_name="magnetic coil vector potential", symbol=r"\mathbf{A}_C")

        if stacked:
            ds = _unstack_BS_ds(ds)

        return ds

    def eval_mod_B(self, pos: ArrayLike):
        """Evaluate the modulus of the magnetic field due to currents flowing in the coil at given positions.

        Parameters
        ----------
        pos : ArrayLike
            Cartesian coordinates of the evaluation points with shape (3,n_positions).

        Returns
        -------
        ds : xr.Dataset
            Dataset containing the magnetic field and its modulus at the evaluation positions.
        """
        ds = self.eval_B(pos)
        ds["mod_B"] = self._mod_vector(ds.B)
        return ds

    def eval_mod_A(self, pos: ArrayLike):
        """Evaluate the modulus of the vector potential due to currents flowing in the coil at given positions.

        Parameters
        ----------
        pos : ArrayLike
            Cartesian coordinates of the evaluation points with shape (3,n_positions).

        Returns
        -------
        ds : xr.Dataset
            Dataset containing the vector potential and its modulus at the evaluation positions.
        """
        ds = self.eval_A(pos)
        ds["mod_A"] = self._mod_vector(ds.A)
        return ds

    def get_as_dataobject(self):
        """Return the coil as an xarray data-set.

        Returns
        -------
        Dataset
            Dataset containing the coil-points and the current.
        """
        ds = xr.Dataset()
        ds["pos"] = self.coil_points
        ds["current"] = self.coil_current
        ds.pos.attrs = {
            "long_name": "Positions of the coil discretization points in Cartesian coordinates."
        }
        ds.current.attrs = {"long_name": "Coil current in [A]."}
        return ds

    def save(self, path: str | Path, **kwargs):
        """Safe the coils discretization points and current in a netcdf file.

        Parameters
        ----------
        path : str | Path
            Defines where to save te file.
        """
        ds = self.get_as_dataobject()
        ds.to_netcdf(path, **kwargs)

    @classmethod
    def load(
        cls,
        path: str | Path,
        quadrature: Literal["segments", "spectral"] = "segments",
        tol: float = 1e-12,
        **kwargs,
    ):
        ds = xr.open_dataset(path, **kwargs)
        return cls(ds.pos, ds.current, quadrature, tol)

    def plot(self, ax=None, show=True, name: str = None, **kwargs):
        """Visualize the coil in 3D via plotly.

        Parameters
        ----------
        ax : plotly.graph_objects.Figure, optional
            Existing plotly figure to add the coil to, by default None
        show : bool, optional
            Whether to show the plot, by default True
        name : str, optional
            Label for the coil.

        Returns
        -------
        plotly.graph_objects.Figure
            3D plotly figure.
        """
        try:
            from plotly import graph_objects as go
        except ImportError as e:
            raise RuntimeError("plotting coils requires 'plotly' to be installed") from e
        if ax is None:
            ax = go.Figure()
        if name is None:
            name = self.__repr__()
        ax.add_trace(
            go.Scatter3d(
                x=self.coil_points[0, :],
                y=self.coil_points[1, :],
                z=self.coil_points[2, :],
                mode="lines",
                name=name,
                **kwargs,
            )
        )
        if show:
            ax.show()
        return ax


class CoilSet(Coil, Mapping):
    def __init__(self, coils: list[Coil], coil_names: list[str] = None):
        """Initialize a coil set from a list of coils.

        Parameters
        ----------
        coils : list[Coil]
            Coils to be added to the set.
        coil_names : list[str], optional
            List of names for the coils, by default None
        """
        if coil_names is None:
            coil_names = [f"coil_{i}" for i in range(len(coils))]
        coils_dict = {}

        # names with _f indicate variables needed for the fortran part
        # NOTE: using a wrapped fortran type resulted in issues with multiprocessing.
        # all relevant arrays for the fortran evaluation of the B-field are saved here.
        # this avoids a loop over the coil-set dict which improves performance in the fieldline tracing
        # TODO: inefficient memory usage as coil-points are basically stored twice
        self._coil_points_f = np.asfortranarray(
            np.concatenate([coil.coil_points for coil in coils], axis=1)
        )
        self._n_coils_f = len(coils)
        self._coil_currents_f = np.empty(self._n_coils_f)
        self._n_points_f = self._coil_points_f.shape[1]
        self._n_points_per_coil_f = np.empty(self._n_coils_f)
        self._coil_points_offsets_f = np.zeros(self._n_coils_f + 1)
        self._n_coil_points_f = np.sum(self._coil_points_f.shape[1])

        for i, (coil_name, coil) in enumerate(zip(coil_names, coils)):
            if not isinstance(coil, Coil):
                raise TypeError(f"Entry {i} in coils is not of type Coil!")
            coils_dict[coil_name] = coil
            self._coil_currents_f[i] = coil.prefactor
            self._n_points_per_coil_f[i] = coil.n_points
        self._coil_points_offsets_f[1:] = np.cumsum(self._n_points_per_coil_f)

        self._coil_currents_f = np.asfortranarray(self._coil_currents_f)
        self._coil_points_offsets_f = np.asfortranarray(self._coil_points_offsets_f)
        self._n_points_per_coil_f = np.asfortranarray(self._n_points_per_coil_f)

        quadratures = {coil.quadrature for coil in coils}
        if len(quadratures) > 1:
            raise ValueError(
                f"All coils of a CoilSet must use the same quadrature, got {quadratures}"
            )
        self.quadrature = quadratures.pop()
        if self.quadrature == "spectral":
            self._spectral = _SpectralQuadrature(coils)

        self.coils = coils_dict

    @classmethod
    def from_simsopt(
        cls,
        coilset,
        quadrature: Literal["segments", "spectral"] = "segments",
        tol: float = 1e-12,
    ):
        """Initialize a gvec CoilSet from a simsopt CoilSet object.

        Parameters
        ----------
        coil : simsopt.field.coilset.CoilSet
            simsopt coilset object.
        quadrature : {"segments", "spectral"}, optional
            Biot-Savart quadrature, see Coil.
        tol : float, optional
            Accuracy of the spectral quadrature, see Coil.

        Returns
        -------
        CoilSet
            GVEC coilset object.
        """
        return cls([Coil.from_simsopt(coil, quadrature, tol) for coil in coilset])

    def __repr__(self):
        return_str = ""
        for coil_name, coil in self.coils.items():
            return_str += f"{coil_name}: {coil}\n"
        return return_str

    def __getitem__(self, key: str):
        return self.coils[key]

    def __iter__(self):
        return iter(self.coils)

    def __len__(self):
        return len(self.coils)

    def get_as_dataobject(self):
        dt = xr.DataTree()
        for coil in self.coils:
            dt[coil] = self.coils[coil].get_as_dataobject()
        return dt

    @classmethod
    def load(
        cls,
        path: str | Path,
        quadrature: Literal["segments", "spectral"] = "segments",
        tol: float = 1e-12,
        **kwargs,
    ):
        dt = xr.open_datatree(path, **kwargs)
        coil_list = [Coil(dt[name].pos, dt[name].current, quadrature, tol) for name in dt]
        coil_names = [name for name in dt]
        return cls(coil_list, coil_names)

    def eval_B(self, pos: ArrayLike):
        """Evaluate the magnetic field due to currents flowing in the coil at given positions.

        Parameters
        ----------
        pos : ArrayLike
            Evaluation positions in xyz with shape (3,n_positions).
            If a DataArray is provided, "xyz" is an expected dimensions.

        Returns
        -------
        xr.Dataset
            Magnetic field at the evaluation positions.
        """

        pos, stacked = _pos2dataarray(pos)

        if (pos.ndim > 2) or (pos.shape[0] != 3):
            raise ValueError(
                f"pos.ndim > 2! Expected array of shape (3,n_positions), but got shape {pos.shape}."
            )
        ds = xr.Dataset(
            data_vars=dict(B=(("xyz", "points"), np.zeros(pos.shape))),
            coords={"xyz": ("xyz", ["x", "y", "z"])},
        )
        ds["pos"] = pos
        ds.B.attrs = dict(long_name="magnetic coil field", symbol=r"\mathbf{B}_C")
        ds.B[:, :] += self._eval_B_direct(pos)
        if stacked:
            ds = _unstack_BS_ds(ds)

        return ds

    def eval_A(self, pos: ArrayLike):
        """Evaluate the vector potential due to currents flowing in the coil at given positions.

        Parameters
        ----------
        pos : ArrayLike
            Evaluation positions in xyz with shape (3,n_positions).

        Returns
        -------
        xr.Dataset
            Vector potential at the evaluation positions.
        """

        pos, stacked = _pos2dataarray(pos)

        if (pos.ndim > 2) or (pos.shape[0] != 3):
            raise ValueError(
                f"pos.ndim > 2! Expected array of shape (3,n_positions), but got shape {pos.shape}."
            )

        n_positions = pos.shape[1]
        A_aux = np.asfortranarray(np.zeros(pos.shape))
        ds = xr.Dataset(
            data_vars=dict(A=(("xyz", "points"), np.zeros(pos.shape))),
            coords={"xyz": ("xyz", ["x", "y", "z"])},
        )
        ds["pos"] = pos
        if self.quadrature == "spectral":
            ds.A[:, :] = self._spectral(pos.values, "A")
        else:
            for coil_name in self.coils:
                coil = self.coils[coil_name]
                _BS.biotsavart_vectorpotential(
                    n_positions=n_positions,
                    xyz=np.asfortranarray(pos),
                    n_points=coil.n_points,
                    n_segments=coil.n_points - 1,
                    coil_points=np.asfortranarray(coil.coil_points),
                    ehat=np.asfortranarray(coil.e_hat_vec),
                    l=np.asfortranarray(coil.L),
                    prefactor=coil.prefactor,
                    a=A_aux,
                )
                ds.A[:, :] += A_aux
                A_aux *= 0.0
        ds.A.attrs = dict(long_name="magnetic coil vector potential", symbol=r"\mathbf{A}_C")

        if stacked:
            ds = _unstack_BS_ds(ds)

        return ds

    def _eval_B_direct(self, pos: ArrayLike):
        """Evaluate the magnetic field due to currents flowing in the coil at given positions.
        This routine skips the xarray wrapping of the output.
        Useful when the B-field evaluation has to be called repeatedly for few positions (e.g. field line tracing).

        Parameters
        ----------
        pos : ArrayLike
            Evaluation positions in xyz with shape (3,n_positions).

        Returns
        -------
        np.ndarray
            Magnetic field at the evaluation positions in the shape (3,n_positions).
        """

        pos = _pos_atleast_2D(pos)
        if (pos.ndim > 2) or (pos.shape[0] != 3):
            raise ValueError(
                f"pos.ndim > 2! Expected array of shape (3,n_positions), but got shape {pos.shape}."
            )

        if self.quadrature == "spectral":
            return self._spectral(pos)
        n_positions = pos.shape[1]
        B = np.asfortranarray(np.zeros(pos.shape))
        _BS.biotsavart_coilset(
            self._n_coils_f,
            self._coil_points_offsets_f,
            self._n_points_per_coil_f,
            self._n_coil_points_f,
            self._coil_points_f,
            self._coil_currents_f,
            n_positions,
            np.asfortranarray(pos),
            B,
        )
        return B

    def plot(self, ax=None, show=True, **kwargs):
        """Visualize the coil set in 3D via plotly.

        Parameters
        ----------
        ax : plotly.graph_objects.Figure, optional
            Existing plotly figure to add the coils to, by default None
        show : bool, optional
            Whether to show the plot, by default True

        Returns
        -------
        plotly.graph_objects.Figure
            3D plotly figure.
        """
        for coil_name in self.coils:
            ax = self.coils[coil_name].plot(ax=ax, show=False, name=coil_name, **kwargs)
        if show:
            ax.show()
        return ax


def check_plane_factory(surf_normal: np.ndarray, surf_point: np.ndarray):
    """Function factory for checking intersection with a plane defined by a normal vector.
    Used for the poincare plots in fieldline tracing.

    Parameters
    ----------
    surf_normal : np.ndarray
        Normal vector of the plane.
    """

    def check_plane(t, R):
        R = np.array(R)
        dot = np.sum((R - surf_point) * surf_normal)
        return dot

    return check_plane


def intersection_planes_from_state(
    state: State, zetas: CoordinateSpec = 3, min_box_size: float = 1e-3
):
    """Create IntersectionPlane objects from a State object at specified zeta positions.

    Parameters
    ----------
    state : State
        GVEC state object to construct the planes from.
    zetas : CoordinateSpec, optional
        Zeta positions of the desired planes.
        If an integer is given linearly spaced zetas will be used. By default 3
    min_box_size : float, optional
        Minimum length of the bounding box, by default 1e-3.

    Returns
    -------
    List[IntersectionPlane]
        List of IntersectionPlane objects.
    """
    warn(
        "intersection_planes_from_state is deprecated and will be removed in future updates! Consider using the new version with state.get_intersection_planes(...)",
        DeprecationWarning,
        stacklevel=2,
    )

    return state.get_intersection_planes(zetas, min_box_size)


class IntersectionPlane:
    def __init__(
        self,
        surf_normal: np.ndarray,
        surf_point: np.ndarray,
        xlim: ArrayLike = np.inf,
        ylim: ArrayLike = np.inf,
        zlim: ArrayLike = np.inf,
        grad_q1: ArrayLike = None,
        grad_q2: ArrayLike = None,
    ):
        """Define a plane for Poincaré plots with a bounding box.

        Parameters
        ----------
        surf_normal : np.ndarray
            Surface normal of the plane.
        surf_point : np.ndarray
            Point on the plane. If grad_q1 and grad_q2 are specified, this is assumed to be the origin.
        xlim : ArrayLike, optional
            X limits of the bounding box, by default np.inf
        ylim : ArrayLike, optional
            Y limits of the bounding box, by default np.inf
        zlim : ArrayLike, optional
            Z limits of the bounding box, by default np.inf
        grad_q1: ArrayLike, optional
            First basis vector in the plane with expected shape (3,). Used for projecting xyz data onto X1.
        grad_q2: ArrayLike, optional
            Second basis vector in the plane with xpected shape (3,). Used for projecting xyz data onto X2.
        """

        self.surf_normal = surf_normal
        self.surf_point = surf_point
        self.xlim = xlim
        self.ylim = ylim
        self.zlim = zlim
        self.grad_q1 = grad_q1
        self.grad_q2 = grad_q2

    def transform_events_to_X1_X2(self, events):
        if self.grad_q1 is None or self.grad_q2 is None:
            warn("Quantities not set, cannot transform events to X1 and X2.")
            return
        X1 = np.dot((events - self.surf_point), self.grad_q1)
        X2 = np.dot((events - self.surf_point), self.grad_q2)
        return (X1, X2)

    def __call__(self, t, R):
        R = np.array(R)
        dot = np.sum((R - self.surf_point) * self.surf_normal)
        return dot


def trace_fieldlines(
    starts: np.ndarray | xr.Dataset,
    coils: CoilSet,
    time: float,
    surf_normals: list[np.ndarray] = None,
    surf_points: list[np.ndarray] = None,
    n_jobs: int = 1,
    return_solves: bool = False,
    verbosity: Literal["WARNING", "INFO", "DEBUG"] = "INFO",
    **kwargs,
):
    """
    Trace magnetic field lines of a coil field.

    Parameters
    ----------
    starts : np.ndarray | xr.Dataset
        Initial positions of the magnetic field lines in Carthesian coordinates. Expected shape (3,n_fieldlines).
    coils : CoilSet
        Coils set used for evaluating the magnetic field.
    time : float
        Time for which to trace the field lines so that t_span = [0,t].
    surf_normals : list[np.ndarray], optional
        List of normal vectors of the planes for which intersections of the field lines should be checked.
        This can then be used for Poincare plots. The default is None
    surf_points : list[np.ndarray], optional
        List of points on the planes for which intersections of the field lines should be checked.
        If None, the origin is used. However, this does not work for the G-frame.
    n_jobs : int, optional
        Number of jobs for parallelization over fieldlines, by default 1.
    return_solves : bool, optional
        Whether to return a list of solve_ivp objects or an xarray datatree.
    verbosity: str
        Level of the logger.

    """
    logging_setup()
    logger = getLogger("gvec_fieldlines")
    logger.setLevel(verbosity)
    if n_jobs > 1 and not has_joblib:
        logger.warning(
            "n_jobs > 1 but joblib not installed, parallelization over fieldlines is not possible. Falling back to n_jobs=1."
        )
        n_jobs = 1

    if isinstance(starts, xr.DataArray):
        starts = _stack_for_BiotSavart(starts)
        starts = starts.transpose("xyz", "points")

    def _push_cart(t, R):
        B = coils._eval_B_direct(R)
        B = B / np.sqrt(np.sum(B**2, axis=0))
        return B[:, 0]

    check_planes = []

    if surf_normals is not None:
        if surf_points is None:
            surf_points = [np.zeros(3) for _ in range(len(surf_normals))]
        for surf_normal, surf_point in zip(surf_normals, surf_points):
            check_planes.append(check_plane_factory(surf_normal, surf_point))

    if "events" not in kwargs:
        kwargs["events"] = check_planes
    else:
        kwargs["events"] = check_planes + kwargs["events"]

    solves = []
    logger.info("Tracing fieldlines using n_jobs=%d", n_jobs)
    if n_jobs > 1:  # embarrassingly parallel over fieldlines
        with parallel_config(n_jobs=n_jobs):
            solves = ProgressParallel(total=starts.shape[1])(
                delayed(solve_ivp)(
                    fun=_push_cart,
                    y0=starts[:, i],
                    t_span=[0, time],
                    **kwargs,
                )
                for i in range(starts.shape[1])
            )
    else:  # serial over fieldlines but still OMP parallelization for magnetic field evaluation
        for i in tqdm(range(starts.shape[1])):
            solve = solve_ivp(
                fun=_push_cart,
                y0=starts[:, i],
                t_span=[0, time],
                **kwargs,
            )
            solves.append(solve)
    if return_solves:
        return solves
    else:
        dt = xr.DataTree()
        logger.debug("creating data-tree")
        for fieldline, output in tqdm(enumerate(solves)):
            coords = {
                "t": output.t,
                "xyz": ["x", "y", "z"],
            }
            for i, t_event in enumerate(output.t_events):
                coords[f"time_event_{i}"] = t_event
            ds = xr.Dataset(
                {
                    "pos": (("xyz", "t"), output.y),
                },
                coords=coords,
            )
            try:
                for i, event_aux in enumerate(kwargs["events"]):
                    ds[f"event_{i}"] = (
                        (f"time_event_{i}", "xyz"),
                        output.y_events[i],
                    )
                    if type(event_aux) is IntersectionPlane:
                        ds_event = ds[f"event_{i}"]
                        mask_x = (event_aux.xlim[0] <= ds_event.sel(xyz="x")) & (
                            ds_event.sel(xyz="x") <= event_aux.xlim[1]
                        )
                        mask_y = (event_aux.ylim[0] <= ds_event.sel(xyz="y")) & (
                            ds_event.sel(xyz="y") <= event_aux.ylim[1]
                        )
                        mask_z = (event_aux.zlim[0] <= ds_event.sel(xyz="z")) & (
                            ds_event.sel(xyz="z") <= event_aux.zlim[1]
                        )
                        ds[f"event_{i}"] = ds_event.where(mask_x & mask_y & mask_z)
                        if hasattr(event_aux, "grad_q1") and hasattr(event_aux, "grad_q2"):
                            X1, X2 = event_aux.transform_events_to_X1_X2(ds[f"event_{i}"])
                            ds[f"event_{i}_X1"] = ((f"time_event_{i}"), X1)
                            ds[f"event_{i}_X2"] = ((f"time_event_{i}"), X2)
            except ValueError:
                logger.debug(
                    f"Error when extracting event-data for event {i} of fieldline {fieldline}. Maybe no intersection occurred."
                )
                pass
            dt[f"fieldline_{fieldline}"] = ds
        return dt


def trace_fieldlines_RZphi(
    starts_RZ: np.ndarray,
    coils: CoilSet,
    turns: int,
    start_phi: float = 0.0,
    phis: float | np.ndarray | list | None = None,
    n_jobs: int = 1,
    return_solves: bool = False,
    verbosity: Literal["WARNING", "INFO", "DEBUG"] = "INFO",
    **kwargs,
):
    """Trace magnetic fieldlines in RZphi

    Parameters
    ----------
    starts_RZ : np.ndarray
        Initial RZ positions of shape `[2,n_fieldlines]` at the `start_phi`.
    coils : CoilSet
        Coils set used for evaluating the magnetic field.
    turns : int
        Number of troidal turns to trace.
    start_phi : float, optional
        Initial starting phi position, by default 0.0
    phis : float | np.ndarray | list | None, optional
        phi positions where the fieldline is saved, by default None. Should be in `[0,2*pi)`
    n_jobs : int, optional
        Number of jobs for parallelization over fieldlines, by default 1.
    return_solves : bool, optional
        Whether to return a list of solve_ivp objects or an xarray datatree, by default False
    verbosity : Literal[&quot;WARNING&quot;, &quot;INFO&quot;, &quot;DEBUG&quot;], optional
        Level of the logger, by default "INFO"
    """
    logging_setup()
    logger = getLogger("gvec_fieldlines")
    logger.setLevel(verbosity)
    if n_jobs > 1 and not has_joblib:
        logger.warning(
            "n_jobs > 1 but joblib not installed, parallelization over fieldlines is not possible. Falling back to n_jobs=1."
        )
        n_jobs = 1

    e_rho = np.zeros(3)
    e_phi = np.zeros(3)
    B = np.zeros(3)
    B_out = np.zeros(2)

    def _push_cyl(t, R):
        e_rho[:] = [np.cos(t), np.sin(t), 0]
        e_phi[:] = [-np.sin(t), np.cos(t), 0]

        B[:] = coils._eval_B_direct([R[0] * np.cos(t), R[0] * np.sin(t), R[1]])[:, 0]
        B_rho = np.dot(B, e_rho)
        B_phi = np.dot(B, e_phi)

        B_out[:] = [R[0] * B_rho / B_phi, R[0] * B[2] / B_phi]
        return B_out

    if phis is None:
        phis = np.array([0.0])
    if any(phis >= 2 * np.pi):
        raise ValueError(f"The provided Phis have to be >= 0 and < 2*pi. phis={phis}")
    phis[phis == 0.0] = 2 * np.pi
    phis = np.sort(phis)

    time = 2 * np.pi * turns + start_phi
    n_phis = len(phis)
    t_evals = np.zeros(turns * n_phis)
    offset = 0
    for i in range(turns):
        t_evals[offset : offset + n_phis] = i * 2 * np.pi + phis
        offset += n_phis
    t_evals = t_evals[np.where(t_evals >= start_phi)]

    solves = []
    logger.info("Tracing fieldlines using n_jobs=%d", n_jobs)
    if n_jobs > 1:  # embarrassingly parallel over fieldlines
        with parallel_config(n_jobs=n_jobs):
            solves = ProgressParallel(total=starts_RZ.shape[1])(
                delayed(solve_ivp)(
                    fun=_push_cyl,
                    y0=starts_RZ[:, i],
                    t_span=[start_phi, time],
                    t_eval=t_evals,
                    **kwargs,
                )
                for i in range(starts_RZ.shape[1])
            )
    else:  # serial over fieldlines but still OMP parallelization for magnetic field evaluation
        for i in tqdm(range(starts_RZ.shape[1])):
            solve = solve_ivp(
                fun=_push_cyl,
                y0=starts_RZ[:, i],
                t_span=[0, time],
                t_eval=t_evals,
                **kwargs,
            )
            solves.append(solve)
    if return_solves:
        return solves
    else:
        dt = xr.DataTree()
        for fieldline, output in enumerate(solves):
            try:
                coords = {
                    "phi": output.t,
                    "RZ": ["R", "Z"],
                }
                ds = xr.Dataset(
                    {
                        "pos": (("RZ", "phi"), output.y),
                    },
                    coords=coords,
                )
                ds["n_phis"] = n_phis
                ds["phis_input"] = phis
                dt[f"fieldline_{fieldline}"] = ds
            except ValueError:
                logger.warning(
                    f"ValueError when gathering data for fieldline {fieldline}. Maybe no intersection occurred."
                )
                pass
        return dt


def get_phi_edge_from_coils(state: State, coil_set: CoilSet | Coil):
    """Calculate the total toroidal flux from the geometry of a state object and the magnetic field of a coil-set.

    Parameters
    ----------
    state : State
        State object used for evaluating the geometry.
    coil_set : CoilSet | Coil
        Coil-set used for evaluating the magnetic field.

    Returns
    -------
    float
        Averaged total toroidal flux.
    """
    # phi = int_C A.dl

    # number of toroidal integration points
    nz = state.get_integration_points()[4]

    # consider full boundary since it might not be in equilibrium with the coils
    zeta = np.linspace(0, 2 * np.pi, nz * state.nfp, endpoint=False)
    ev = state.evaluate("pos", "e_theta", "g_tt", rho=1.0, zeta=zeta).squeeze()
    ev_coils = coil_set.eval_A(ev.pos)
    l_norm = ev.e_theta / np.sqrt((ev.e_theta**2).sum(dim="xyz"))

    # dl(i) = sqrt(g_ii) * du^i
    Adl = xr.dot(ev_coils.A, l_norm, dim="xyz") * np.sqrt(ev.g_tt)
    delta_zeta = zeta[1] - zeta[0]

    # average toroidaly, integrate poloidaly
    Psi = delta_zeta * (Adl * Adl.pol_weight).sum(dim=("pol", "tor")) / (2 * np.pi)
    return Psi.item()
