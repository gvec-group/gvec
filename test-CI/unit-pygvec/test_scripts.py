"""test the gvec.scripts subpackage

Only very simple tests for now.
"""

import os
from pathlib import Path
import shutil
import subprocess
import re

import pytest

try:
    import numpy as np
    import xarray as xr

    import gvec
except ImportError:
    pass  # tests will be skipped via the `check_import` fixture


DATA = Path(__file__).parent / "../data"
default_rtol_atol = dict(rtol=1e-5, atol=1e-8)

# === FIXTURES === #


@pytest.fixture(autouse=True)
def prepare_testcaserundir(tmp_path, util):
    """Prepare the test case run directory"""
    testcase = "w7x"
    shutil.copytree(
        Path(__file__).parent / "../examples/" / testcase, tmp_path, dirs_exist_ok=True
    )
    source = Path.cwd()
    with util.chdir(tmp_path):
        yield


# === TESTS === #


def test_version():
    """
    Test the version of the main script
    """
    proc = subprocess.run(["pygvec", "-V"], capture_output=True)
    m = re.match(r"pyGVEC v(\S+)", proc.stdout.decode())
    assert m is not None
    assert m.group(1) == gvec.__version__
    assert proc.returncode == 0


def test_build_type():
    """
    Test if the build type is correct
    """
    import gvec._compile_options as opts

    envvars = {
        key: os.environ.get(key, None)
        for key in ["SKBUILD_CMAKE_BUILD_TYPE", "CMAKE_BUILD_TYPE", "CMP_MODE"]
    }
    values = set(envvars.values()) - {None}

    if len(values) > 1:
        pytest.skip(f"Inconsistent build type environment variables: {envvars}")
    elif len(values) == 0:
        build_type = "Release"
    else:
        build_type = values.pop()

    assert build_type == opts.CMAKE_BUILD_TYPE


@pytest.mark.parametrize("mode", ["", "run", "to-cas3d", "convert-params"])
def test_help(mode):
    """
    Test the help message of the main script
    """
    if mode == "":
        args = ["pygvec", "-h"]
    else:
        args = ["pygvec", mode, "-h"]

    proc = subprocess.run(args, capture_output=True)
    assert proc.returncode == 0


def test_run():
    parameters = gvec.util.read_parameters("parameter.ini")
    run = gvec.run(parameters)
    assert isinstance(run, gvec.FixedBoundaryRun)


def test_run_recover_from_error():
    """Test if GVEC exits cleanly after an error and can run again."""
    parameters = gvec.util.read_parameters("parameter.ini")
    parameters["X1_b_cos"][1, 0] = -1.0
    with pytest.raises(gvec.errors.InitializationError):
        gvec.run(parameters)

    parameters = gvec.util.read_parameters("parameter.ini")
    parameters["maxIter"] = 1
    run = gvec.run(parameters)


def test_convert_wout():
    """The converted statefile reproduces the VMEC boundary point at theta=zeta=0."""
    wout = DATA / "wout_test-signgs-neg-asymT.nc"
    proc = subprocess.run(["pygvec", "convert-wout", wout, "out"], capture_output=True)
    assert proc.returncode == 0
    state = gvec.load_state("out/parameter.ini", next(Path("out").glob("*State*.dat")))
    with xr.open_dataset(wout) as ds:
        rho = np.sqrt(ds.phi / ds.phi[-1]).values
        R, Z = float(ds.rmnc[-1].sum()), float(ds.zmnc[-1].sum())
        iota_wout = -ds.iotaf.values  # sign flip due to zeta flip
    pos = state.evaluate("pos", rho=1.0, theta=0.0, zeta=0.0).pos.squeeze().values
    np.testing.assert_allclose(pos, [R, 0.0, Z], rtol=1e-10, atol=1e-12)
    iota = state.evaluate("iota", rho=rho).iota.values
    np.testing.assert_allclose(iota, iota_wout, rtol=1e-10, atol=1e-6)


@pytest.mark.parametrize("param", [("sgrid", "nElems"), "X1X2_deg", "LA_deg"])
def test_run_missing_parameter(param):
    parameters = gvec.util.read_parameters("parameter.ini")
    if isinstance(param, tuple):
        del parameters[param[0]][param[1]]
    else:
        del parameters[param]
    with pytest.raises(gvec.errors.MissingParameterError):
        gvec.run(parameters)


@pytest.mark.parametrize(
    "param,value",
    [
        ("X1X2_deg", 1.5),
        ("X1_mn_max", [3]),
        ("X1_mn_max", [3, 2, 1]),
        ("X2_mn_max", [1.5, 2]),
        (("pres", "type"), "invalid"),
    ],
)
def test_run_invalid_parameter(param, value):
    parameters = gvec.util.read_parameters("parameter.ini")
    if isinstance(param, tuple):
        parameters[param[0]][param[1]] = value
    else:
        parameters[param] = value
    with pytest.raises(gvec.errors.InvalidParameterError):
        gvec.run(parameters)


@pytest.mark.parametrize("which_read", ["hmap", "boundaryFromFile"])
def test_run_netcdf_error(which_read):
    parameters = gvec.util.read_parameters("parameter.ini")
    run = gvec.run(parameters)
    if which_read == "hmap":
        parameters["which_hmap"] = 21
        parameters["hmap_ncfile"] = "non_existing_file.nc"
    if which_read == "boundaryFromFile":
        parameters["getBoundaryFromFile"] = 1
        parameters["boundary_filename"] = "non_existing_file.nc"

    with pytest.raises(FileNotFoundError):
        gvec.run(parameters)

    parameters = gvec.util.read_parameters("parameter.ini")
    parameters["maxIter"] = 1
    run = gvec.run(parameters)


@pytest.mark.parametrize("suffix", ["ini", "yaml", "toml"])
def test_run_stages(suffix):
    """
    Test the run_stages function
    """
    args = [f"parameter.{suffix}"]
    gvec.scripts.run.main(args)

    assert Path(f"W7X_{suffix}_State_final.dat").exists()
    assert Path(f"parameter_W7X_{suffix}_final.ini").exists()


def test_run_timings(fresh_profiler):
    """
    Test that `--timings` writes the scope-profiler measurements to `{ProjectName}_timings.h5`
    and leaves the profiler inactive
    """
    gvec.scripts.run.main(["parameter.toml", "--timings"])

    assert Path("W7X_toml_timings.h5").exists()
    assert not gvec.profiling.ProfileManager.is_active()


def test_picard_auto():
    """
    Test the if the picard_current auto mode achieves "zero" current
    """
    parameters = gvec.util.read_parameters("parameter.toml")
    parameters["picard_current"] = "auto"
    ProjectName = "Test_auto"
    parameters["projectname"] = ProjectName
    run = gvec.run(parameters)
    diagnostics = run.diagnostics_minimizer
    assert diagnostics.force_X1[-1].data <= 1e-4
    assert diagnostics.force_X2[-1].data <= 1e-4
    assert diagnostics.force_LA[-1].data <= 1e-4

    assert Path(f"{ProjectName}_State_final.dat").exists()
    assert Path(f"parameter_{ProjectName}_final.ini").exists()
    rho = np.sqrt(np.linspace(0, 1, 256))
    rho[0] = 1e-4
    ev = run.state.evaluate("I_tor", "iota_curr", rho=rho, theta="int", zeta="int")
    assert ev.iota_curr.max().data < 1e-6


@pytest.mark.parametrize("ptype", ["interpolation", "polynomial", "bspline"])
def test_I_tor_types(ptype):
    """Test if all types of I_tor profiles result in valid current optimization."""
    parameters = gvec.util.read_parameters("parameter.toml")
    parameters["picard_current"] = "auto"
    ProjectName = f"Test_Itor_type_{ptype}"
    parameters["projectname"] = ProjectName

    # integrated two power profile (1-x²)
    coefs = 6000 * np.array([0, 1, 0, -1 / 3])
    rho = np.sqrt(np.linspace(1e-4, 1, 50))
    rho2 = rho**2

    # integrated two power profile (1-x²)
    def I_tor_tp(rho2):
        return 6000 * (rho2 - rho2**3 / 3)

    I_tor = I_tor_tp(rho2)

    match ptype:
        case "interpolation":
            parameters["I_tor"] = dict(type=ptype, rho2=rho2, vals=I_tor)
        case "polynomial":
            parameters["I_tor"] = dict(type=ptype, coefs=coefs)
        case "bspline":
            from .test_profiles import poly2bspl_coeff

            c_bspl = np.zeros(len(coefs))
            knots = np.concatenate([np.zeros(len(coefs)), np.ones(len(coefs))])
            for j in range(len(coefs)):
                c_bspl[j] = poly2bspl_coeff(coefs, j, knots)
            parameters["I_tor"] = dict(type=ptype, coefs=c_bspl, knots=knots)

    run = gvec.run(parameters, keep_intermediates="all", loglevel="DEBUG")
    diagnostics = run.diagnostics_minimizer
    assert diagnostics.force_X1[-1].data <= 1e-4
    assert diagnostics.force_X2[-1].data <= 1e-4
    assert diagnostics.force_LA[-1].data <= 1e-4

    assert Path(f"{ProjectName}_State_final.dat").exists()
    assert Path(f"parameter_{ProjectName}_final.ini").exists()

    rho = run.diagnostics_stage[f"stage_{run.nth_stage}"].rho
    diagnostics = run.diagnostics_stage[f"stage_{run.nth_stage}"]

    np.testing.assert_allclose(I_tor_tp(rho**2), run.state.I_tor(rho**2))
    np.testing.assert_allclose(I_tor_tp(rho**2), diagnostics.I_tor, atol=1e-2)
    np.testing.assert_allclose(diagnostics.I_tor_delta, 0.0, atol=1e-2)

    assert diagnostics.rms_iota.item() < 1e-8
    assert diagnostics.rms_iota_fit.item() < 1e-4
    np.testing.assert_allclose(diagnostics.iota_delta, 0.0, atol=1e-3)


def test_maxRestarts():
    """Test if maxRestarts aborts correctly"""
    parameters = gvec.util.read_parameters("parameter.toml")
    parameters["picard_current"] = gvec.util.CaseInsensitiveDict(
        dict(maxRestarts=10, iota_tol=1e-6, target="iota")
    )
    ProjectName = "Test_maxRestarts"
    parameters["projectname"] = ProjectName

    parameters["stages"] = [
        {
            "picard_current": {"maxRestarts": 1, "target": "iota"},
            "minimize_tol": 1e-4,
        },
        {"picard_current": {"maxRestarts": 2}, "target": "iota"},
    ]
    run_with_stages = gvec.run(parameters)

    for n, stage in enumerate(run_with_stages.diagnostics_stage):
        assert n + 1 >= run_with_stages.diagnostics_stage[stage].n_updates.item(), (
            f"In stage {n} maxRestarts was violated! allowed restarts: {n + 1}, performed restarts: {run_with_stages.diagnostics_stage[stage].n_updates.item()}"
        )


def test_stages_without_current():
    """Test if stages run without current optimization"""
    parameters = gvec.util.read_parameters("parameter.toml")
    parameters["picard_current"] = "off"
    ProjectName = parameters["ProjectName"]
    del parameters["I_tor"]
    parameters["stages"] = [
        {"minimize_tol": 1e-2, "sgrid": {"nelems": 2}},
        {"minimize_tol": 1e-3, "sgrid": {"nelems": 3}},
    ]
    run_with_stages = gvec.run(parameters, keep_intermediates="all")
    final_rundir = run_with_stages.rundir
    assert Path(f"{ProjectName}_State_final.dat").exists()
    assert Path(f"parameter_{ProjectName}_final.ini").exists()
    assert Path(f"{ProjectName}_gvec_stages").is_dir()
    assert final_rundir.is_dir()
    assert (final_rundir / "stdout.txt").exists()
    with open(final_rundir / "stdout.txt", "r") as file:
        stdout = file.read()
    assert "Iteration finished, |force| in relative tolerance" in stdout


@pytest.mark.parametrize("QUASR_ID", [112714])
def test_quasr_download(QUASR_ID, tmp_path):
    try:
        json = gvec.scripts.quasr.get_json_from_quasr(
            QUASR_ID, tmp_path / "quasr-{QUASR_ID:07d}.json"
        )
    except RuntimeError as e:
        pytest.skip(f"Skipping test_quasr_download: {e}")
    json_ref = DATA / f"quasr-{QUASR_ID:07d}.json"
    with (
        open(json, "r") as file,
        open(json_ref, "r") as reference,
    ):
        assert file.read().strip() == reference.read().strip()


@pytest.mark.parametrize("QUASR_ID", [112714])
@pytest.mark.parametrize(
    "opts",
    [
        ["-v"],
        ["--clean=1e-8"],
        ["--stellsym"],
        ["--clean=1e-6", "--stellsym"],
        ["--stellsym", "--cutoff=5"],
    ],
    ids=["verbose", "clean", "stellsym+even_points", "clean+stellsym", "stellsym+cutoff"],
)
def test_quasr_file(QUASR_ID, opts, tmp_path, util):
    """
    Test the load-quasr script
    """
    hmap = Path(f"quasr-{QUASR_ID:07d}-Gframe.nc")
    with util.chdir(tmp_path):
        # run from quasr boundary file
        args = ["-f", str(DATA / f"quasr-{QUASR_ID:07d}-boundary.nc"), *opts]
        gvec.scripts.quasr.main(args)
        assert hmap.exists()
        # generate boundary file from previous run
        dict_out = gvec.gframe.read_Gframe_ncfile(hmap)
        dict_surf = gvec.gframe.to_surface(dict_out)
        gvec.scripts.quasr.save_xyz(
            dict_surf["xyz"],
            dict_surf["nfp"],
            "TEST2-boundary.nc",
            attrs={"creator": "test_script"},
        )
        # run from boundary file
        args = ["-f", "TEST2-boundary.nc", *opts]
        hmap2 = Path("TEST2-Gframe.nc")
        gvec.scripts.quasr.main(args)
        assert hmap2.exists()
        # now compare the boundary computed from the Gframe file that was started with the TEST2-boundary.nc
        dict_out2 = gvec.gframe.read_Gframe_ncfile(hmap2)
        dict_surf2 = gvec.gframe.to_surface(dict_out)
        np.testing.assert_allclose(
            dict_surf["xyz"],
            dict_surf2["xyz"],
            **default_rtol_atol,
            err_msg="xyz boundary after rerun does not match.",
        )
        # run conversion to RZ
        dict_RZ = gvec.gframe.to_RZ(
            dict_surf["xyz"], dict_surf["nfp"], nzeta=4, ntheta=10, tolerance=1e-4
        )
        assert np.all(
            [
                var in dict_RZ
                for var in [
                    "R",
                    "Z",
                    "zeta",
                    "theta",
                    "lasym",
                    "Mmax",
                    "Nmax",
                    "Rc",
                    "Rs",
                    "Zc",
                    "Zs",
                ]
            ]
        )


@pytest.mark.parametrize("QUASR_ID", [112714, 2021217, 122335, 10534, 49962])
def test_quasr_full(QUASR_ID, tmp_path, util):
    pytest.importorskip("simsopt")
    try:
        json = gvec.scripts.quasr.get_json_from_quasr(
            QUASR_ID, tmp_path / "quasr-{QUASR_ID:07d}.json"
        )
    except RuntimeError as e:
        pytest.skip(f"Skipping test_quasr_download: {e}")
    hmap = Path(f"quasr-{QUASR_ID:07d}-Gframe.nc")
    with util.chdir(tmp_path):
        args = [f"{QUASR_ID:07d}"]
        gvec.scripts.quasr.main(args)
        assert hmap.exists()


@pytest.mark.parametrize("QUASR_ID", [112714, 2021217])
def test_quasr_fieldlines_full(QUASR_ID, tmp_path, util):
    pytest.importorskip("simsopt")
    from gvec.scripts.quasr import generate_quasr_case

    try:
        json = gvec.scripts.quasr.get_json_from_quasr(
            QUASR_ID, tmp_path / "quasr-{QUASR_ID:07d}.json"
        )
    except RuntimeError as e:
        pytest.skip(f"Skipping test_quasr_download: {e}")
    id_path = tmp_path / f"quasr-{QUASR_ID:07d}"
    hmap = id_path / f"quasr-{QUASR_ID:07d}-Gframe.nc"
    fieldlines = id_path / f"quasr-{QUASR_ID:07d}-fieldlines.nc"
    poincare = id_path / f"quasr-{QUASR_ID:07d}-poincare.png"
    coils = id_path / f"quasr-{QUASR_ID:07d}-coils.nc"
    with util.chdir(tmp_path):
        generate_quasr_case(
            QUASR_ID,
            save_path=tmp_path,
            time=100,
            totalIter=2,
            n_fieldlines=3,
            tol=1e-4,
            atol=1e-5,
            rtol=1e-6,
            max_step=np.inf,
        )
        assert hmap.exists()
        assert fieldlines.exists()
        assert poincare.exists()
        assert coils.exists()


@pytest.mark.parametrize("QUASR_ID", [10534])
@pytest.mark.parametrize("nt", ["--nt=79", "--nt=80"], ids=["odd_t", "even_t"])
@pytest.mark.parametrize("nz", ["--nz=77", "--nz=78"], ids=["odd_z", "even_z"])
def test_quasr_post(QUASR_ID, nt, nz, tmp_path, util):
    pytest.importorskip("simsopt")
    try:
        json = gvec.scripts.quasr.get_json_from_quasr(
            QUASR_ID, tmp_path / "quasr-{QUASR_ID:07d}.json"
        )
    except RuntimeError as e:
        pytest.skip(f"Skipping test_quasr_download: {e}")
    hmap = Path(f"quasr-{QUASR_ID:07d}-Gframe.nc")
    with util.chdir(tmp_path):
        args = [f"{QUASR_ID:07d}", nt, nz]
        gvec.scripts.quasr.main(args)
        assert hmap.exists()
        # test visualization
        gvec.vtk.gframe_to_vtk(hmap, "test0_visu")
        gvec.vtk.gframe_to_vtk(
            hmap,
            "test1_visu",
            zeta_visu=np.linspace(0, 0.1, 6),
            theta_visu=np.linspace(0, 0.1, 6),
            box_axis=[0.1, 0.1],
        )
        gvec.vtk.gframe_to_vtk(
            hmap,
            "test2_visu",
            theta_visu=np.linspace(0, 2 * np.pi, 7),
        )
        # test reading and writing of Gframe file:
        dict_out = gvec.gframe.read_Gframe_ncfile(hmap)
        file2 = Path("test-Gframe.nc")
        gvec.gframe.write_Gframe_ncfile(file2, dict_out)
        dict_out2 = gvec.gframe.read_Gframe_ncfile(file2)
        # compare the dictionaries
        for key, val in dict_out["axis"].items():
            assert key in dict_out2["axis"], f"variable 'axis/{key}' not found"
            val2 = dict_out2["axis"][key]
            np.testing.assert_allclose(
                val, val2, **default_rtol_atol, err_msg=f"variable 'axis/{key}' does not match."
            )
        for key, val in dict_out["boundary"].items():
            assert key in dict_out2["boundary"], f"variable 'boundary/{key}' not found"
            val2 = dict_out2["boundary"][key]
            np.testing.assert_allclose(
                val,
                val2,
                **default_rtol_atol,
                err_msg=f"variable 'boundary/{key}' does not match.",
            )
