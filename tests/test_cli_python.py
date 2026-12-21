"""
The CLI and the Python API must give the same results for the same image and inputs: both
run the same C++ (runMagic), one reading files, the other taking arrays.

    cmake -S . -B build && cmake --build build      # the CLI, build/magic
    uv sync                                         # the Python module
    uv run pytest tests/test_cli_python.py
"""
import os
import subprocess
from pathlib import Path
from types import SimpleNamespace

import netCDF4
import numpy as np
import pytest
import xarray as xr

import specmagic

REPO = Path(__file__).resolve().parents[1]
MAGIC = REPO / "build" / "magic"
OUTPUTS = ("GHI", "DNI", "CAL", "CSR")

# A small output grid over Europe, so that a run takes seconds
GRID = {27: 31, 28: 41, 29: 50.0, 30: 5.0, 31: 0.2}     # latdim, londim, latbegin, lonbegin, dxy
START = np.datetime64("2026-06-21T12:00")
RESOLUTION = 2000
PIXELS = 5568

pytestmark = pytest.mark.skipif(not MAGIC.exists(), reason=f"the CLI is not built ({MAGIC})")


def make_home(home):
    """A home for magic: the repository's tables, a config with GRID, and output directories."""
    for name in ("luts", "satellites"):
        (home / name).symlink_to(REPO / name)
    # The climatologies one by one, so that the tests can add MODIS maps without touching the repository
    (home / "climatologies").mkdir()
    for path in (REPO / "climatologies").iterdir():
        if path.name != "modis-brdf":
            (home / "climatologies" / path.name).symlink_to(path)
    for name in OUTPUTS:
        (home / "out" / name).mkdir(parents=True)

    lines, value_index = [], 0
    for line in (REPO / "magic-config.asc").read_text().splitlines(keepends=True):
        value, _, comment = line.partition("#")
        if value.strip():
            if value_index in GRID:
                line = f"{GRID[value_index]}\t\t# {comment.strip()}\n"
            value_index += 1
        lines.append(line)
    (home / "magic-config.asc").write_text("".join(lines))
    return home


def make_image():
    """A full disc of counts with smooth brightness and a band of clouds."""
    y, x = np.mgrid[0:PIXELS, 0:PIXELS]
    counts = 400 + 300 * np.sin(x / 300.0) * np.cos(y / 500.0)
    counts[(y // 150) % 7 == 0] = 2800
    return xr.DataArray(counts.astype(np.int16), dims=("y", "x"), name="vis_06",
                        attrs={"resolution": RESOLUTION, "calibration": "counts",
                               "start_time": str(START).replace("T", " ") + ":00"})


def make_inputs(lat, lon):
    """Input fields on the output grid, with gaps and values outside the LUT axes."""
    rng = np.random.default_rng(1)
    shape = (len(lat), len(lon))

    def field(name, values, provenance):
        return xr.DataArray(values.astype(np.float32), dims=("lat", "lon"), coords={"lat": lat, "lon": lon},
                            name=name, attrs={"provenance": provenance})

    h2o = rng.uniform(5, 40, shape)
    h2o[:10, :10] = np.nan                        # outside a regional model's domain
    vis, nir = rng.uniform(0.02, 0.3, shape), rng.uniform(0.1, 0.5, shape)
    land = (rng.uniform(size=shape) > 0.3).astype(float)
    vis[land == 0] = np.nan
    nir[land == 0] = np.nan
    return {"aerosol": field("aod", rng.uniform(0.02, 3.0, shape), "test aod"),
            "ozone": field("o3", rng.uniform(190, 560, shape), "test o3"),
            "water_vapour": field("h2o", h2o, "test h2o"),
            "albedo_vis": field("albedo_vis", vis, "test albedo_vis"),
            "albedo_nir": field("albedo_nir", nir, "test albedo_nir"),
            "land": field("albedo_land", land, "test land")}


@pytest.fixture(scope="module")
def case(tmp_path_factory):
    """The home with the image for the CLI, the image and inputs for Python, and the input files."""
    home = make_home(tmp_path_factory.mktemp("home"))
    image = make_image()
    image_path = specmagic.write_image(image, home)
    (home / "image_list.txt").write_text(f"{image_path}\n")

    lat, lon = specmagic.output_grid(home, "mtg")
    inputs = make_inputs(lat, lon)
    files = specmagic.write_inputs(home / "inputs", **inputs)
    return SimpleNamespace(home=home, image=image, inputs=inputs, files=files)


@pytest.fixture(scope="module")
def without_inputs(case):
    """The Python run without any input fields, which several tests compare against."""
    return specmagic.run(case.image, home=case.home)


def run_cli(case, files, albedo_fallback="LANDMAP"):
    """The CLI's outputs and their global attributes, for the given input files."""
    env = {**os.environ, "SATELLITE": "mtg", "ALBEDO_FALLBACK": albedo_fallback, "STRICT_INPUTS": "0", "OMP_NUM_THREADS": "4",
           "AEROSOL_FILE": str(files.get("aerosol", "")), "OZONE_FILE": str(files.get("ozone", "")),
           "WATER_VAPOUR_FILE": str(files.get("water_vapour", "")), "ALBEDO_FILE": str(files.get("albedo", ""))}
    subprocess.run([str(MAGIC), f"{case.home}/", "vis_06", "0"], cwd=case.home, env=env, check=True,
                   stdout=subprocess.DEVNULL)

    stamp = str(START).replace("-", "").replace("T", "").replace(":", "")
    out = {}
    for name in OUTPUTS:
        with xr.open_dataset(case.home / "out" / name / f"{name}{stamp}.nc", mask_and_scale=False) as ds:
            out[name] = ds[name].values[0]
            attrs = dict(ds.attrs)
    return out, attrs


def assert_outputs_equal(a, b):
    for name in OUTPUTS:
        np.testing.assert_array_equal(np.asarray(a[name]), np.asarray(b[name]), err_msg=name)


def assert_same(case, inputs, files, albedo_fallback="LANDMAP"):
    """The CLI with the files and Python with the inputs give the same outputs and attributes."""
    cli, cli_attrs = run_cli(case, files, albedo_fallback)
    py = specmagic.run(case.image, home=case.home, albedo_fallback=albedo_fallback, **inputs)
    assert_outputs_equal(py, cli)
    assert py.attrs == cli_attrs
    return py


## ------ The CLI and Python agree ------

def test_without_inputs(case):
    py = assert_same(case, {}, {})
    assert (py.GHI.values > 0).mean() > 0.5


def test_with_every_input(case):
    py = assert_same(case, case.inputs, case.files)
    assert "clipped to LUT" in py.attrs["aod_usage"]
    assert py.attrs["h2o_source"] == "test h2o"


def test_inputs_change_the_result(case, without_inputs):
    with_inputs = specmagic.run(case.image, home=case.home, **case.inputs)
    assert not np.array_equal(without_inputs.GHI.values, with_inputs.GHI.values)


## ------ Input files the CLI must not use ------

def write_aod(case, name, values, dims=("lat", "lon"), encoding=None):
    """An aerosol file on the output grid, written as some other tool might."""
    aod = case.inputs["aerosol"]
    ds = xr.Dataset({"aod": (dims, values, {"provenance": "test aod"})}, coords={"lat": aod.lat, "lon": aod.lon})
    path = case.home / "inputs" / name
    ds.to_netcdf(path, encoding={"aod": encoding or {"dtype": "float32", "_FillValue": None}})
    return path


@pytest.mark.parametrize("layout, problem", [
    ("time", "must have exactly the dimensions (lat, lon)"),
    ("lon_lat", "must have exactly the dimensions (lat, lon)"),
    ("packed", "is packed"),
])
def test_cli_refuses_a_malformed_file(case, without_inputs, layout, problem):
    aod = case.inputs["aerosol"].values
    if layout == "time":
        path = write_aod(case, "aod_time.nc", np.stack([aod] * 3), ("time", "lat", "lon"))
    elif layout == "lon_lat":
        path = write_aod(case, "aod_lon_lat.nc", aod.T, ("lon", "lat"))
    else:
        path = write_aod(case, "aod_packed.nc", aod,
                         encoding={"dtype": "int16", "scale_factor": 0.001, "_FillValue": -1})

    # The CLI does not use the file, and falls back to the climatology for it
    cli, attrs = run_cli(case, {"aerosol": path})
    assert_outputs_equal(cli, without_inputs)
    assert attrs["aod_source"] == "aerosol climatology (input missing)"
    assert problem in attrs["input_problems"]


def test_cli_fill_value_falls_back_like_nan(case):
    aod = case.inputs["aerosol"].values.copy()
    aod[5:15, 5:20] = np.nan
    path = write_aod(case, "aod_fill.nc", aod, encoding={"dtype": "float32", "_FillValue": -999.0})
    with xr.open_dataset(path, mask_and_scale=False) as ds:
        assert (ds.aod.values == -999).any()

    py = assert_same(case, {"aerosol": case.inputs["aerosol"].copy(data=aod)}, {"aerosol": path})
    assert "% climatology" in py.attrs["aod_usage"]
    assert "0.0% climatology" not in py.attrs["aod_usage"]


## ------ Unusable inputs and errors ------

def unusable_aerosol(case):
    """An aerosol field that Python cannot use: off the output grid, in units it does not know."""
    return case.inputs["aerosol"].isel(lat=slice(0, -1)).assign_attrs(units="mm")


def test_unusable_input_is_recorded_alike(case):
    # The CLI cannot read a file without aod, and Python cannot convert units it does not know
    cli, cli_attrs = run_cli(case, {"aerosol": case.files["ozone"]})
    py = specmagic.run(case.image, home=case.home, aerosol=unusable_aerosol(case))

    assert_outputs_equal(py, cli)
    without_problems = lambda attrs: {k: v for k, v in attrs.items() if k != "input_problems"}
    assert without_problems(py.attrs) == without_problems(cli_attrs)
    assert py.attrs["aod_source"] == "aerosol climatology (input missing)"
    assert "units 'mm'" in py.attrs["input_problems"]
    assert "aod is not in input" in cli_attrs["input_problems"]


def test_strict_python_raises_for_an_unusable_input(case):
    with pytest.raises(RuntimeError, match="units 'mm'"):
        specmagic.run(case.image, home=case.home, aerosol=unusable_aerosol(case), strict=True)


def test_error_in_the_loop_is_a_python_exception(case):
    # Antarctic ozone in October lies outside the ozone LUT, which magic does not allow
    october = case.image.assign_attrs(start_time="2026-10-15 12:00:00")
    with pytest.raises(RuntimeError, match="outside"):
        specmagic.run(october, home=case.home, grid=(-68, -64, -20, 20, 0.5))


## ------ A series of images ------

def test_series_is_each_image_in_turn(case):
    # The images keep the start_time attribute of the first, as a slice of a series does;
    # their own time is the coordinate
    times = np.array(["2026-06-21T12:00", "2026-06-21T17:00"], dtype="datetime64[ns]")
    series = xr.concat([case.image.assign_coords(start_time=t) for t in times], dim="start_time")

    # Water vapour for each image, the second without its eastern half
    h2o = case.inputs["water_vapour"].assign_attrs(units="kg m-2")
    h2o = xr.concat([h2o, h2o.where(h2o.lon < h2o.lon.mean())], dim="time").assign_coords(time=times)
    inputs = {**case.inputs, "water_vapour": h2o}
    out = specmagic.run(series, home=case.home, **inputs)

    np.testing.assert_array_equal(out.time.values, times)
    shares = []
    for i in range(len(times)):
        one = specmagic.run(series.isel(start_time=i), home=case.home, **inputs)
        assert_outputs_equal(out.isel(time=i), one)
        assert out.h2o_source.values[i] == one.attrs["h2o_source"]
        shares.append(float(one.attrs["h2o_usage"].split("%")[0]))

    # The usage is over the day pixels of both images, so it lies between theirs
    assert shares[0] > shares[1]
    assert shares[1] < float(out.attrs["h2o_usage"].split("%")[0]) < shares[0]
    assert "h2o_source" not in out.attrs and out.h2o_source.values[0] != out.h2o_source.values[1]
    assert out.GHI.attrs["units"] == "W m-2"


def test_series_without_its_own_times_is_refused(case):
    # Concatenated without a time coordinate, every image keeps the start_time attribute of the first
    series = xr.concat([case.image, case.image], dim="t")
    with pytest.raises(ValueError, match="each needs its own time"):
        specmagic.run(series, home=case.home)


def test_series_over_a_day_and_month_boundary(case):
    # The tables are read again for July, and the albedo of each day is its own
    times = np.array(["2026-06-30T12:00", "2026-07-01T12:00"], dtype="datetime64[ns]")
    series = xr.concat([case.image.assign_coords(start_time=t) for t in times], dim="start_time")
    days = times.astype("datetime64[D]").astype("datetime64[ns]")

    def by_day(field, factor):
        return xr.concat([field, field * factor], dim="time").assign_coords(time=days)

    inputs = {"albedo_vis": by_day(case.inputs["albedo_vis"], 0.5),
              "albedo_nir": by_day(case.inputs["albedo_nir"], 0.5), "land": by_day(case.inputs["land"], 1)}
    out = specmagic.run(series, home=case.home, **inputs)

    for i in range(len(times)):
        one = specmagic.run(series.isel(start_time=i), home=case.home, **inputs)
        assert_outputs_equal(out.isel(time=i), one)
        assert out.albedo_vis_source.values[i] == one.attrs["albedo_vis_source"]


## ------ MODIS under the albedo input ------

MODIS_SOURCES = ("Band1", "Band2", "Band3", "Band4", "Band5", "Band6", "Band7", "vis", "nir", "shortwave")


@pytest.fixture(scope="module")
def modis(case):
    """
    MODIS BRDF maps in the home, as magic reads them: (month, lon, lat) on the global 0.05
    degree grid, in thousandths. An albedo of 0.35 in every band (fiso only), for June and
    the latitudes around the output grid; the rest is fill.
    """
    directory = case.home / "climatologies" / "modis-brdf"
    directory.mkdir()
    for source in MODIS_SOURCES:
        path = directory / f"Climatology_monthly_BRDF_parameters_MODIS_MCD43C1_{source}.nc"
        with netCDF4.Dataset(path, "w") as nc:
            for dim, size in (("month", 12), ("lon", 7200), ("lat", 3600)):
                nc.createDimension(dim, size)
            for name, value in (("FISO_MEAN", 350), ("FVOL_MEAN", 0), ("FGEO_MEAN", 0)):
                var = nc.createVariable(name, "i2", ("month", "lon", "lat"), zlib=True,
                                        chunksizes=(1, 720, 360), fill_value=32767)
                var.set_auto_maskandscale(False)
                var[5, :, 550:910] = value          # June, 44.5 to 62.5 N
    return directory


def albedo_inputs(case):
    return {kind: case.inputs[kind] for kind in ("albedo_vis", "albedo_nir", "land")}


def test_modis_is_the_fallback_under_the_albedo_input(case, modis):
    inputs = albedo_inputs(case)
    landmap = specmagic.run(case.image, home=case.home, **inputs)
    with_modis = specmagic.run(case.image, home=case.home, albedo_fallback="MODIS-LANDMAP", **inputs)

    # Where the input has an albedo, it is used whatever the fallback; elsewhere MODIS
    # replaces the land-use albedo
    has_input = np.isfinite(inputs["albedo_vis"].values) & np.isfinite(inputs["albedo_nir"].values)
    np.testing.assert_array_equal(with_modis.GHI.values[has_input], landmap.GHI.values[has_input])
    assert not np.array_equal(with_modis.GHI.values[~has_input], landmap.GHI.values[~has_input])
    assert "MODIS albedo (else land-use)" in with_modis.attrs["albedo_usage"]
    assert "land-use albedo" in landmap.attrs["albedo_usage"]


def test_cli_and_python_agree_with_modis_under_the_albedo_input(case, modis):
    assert_same(case, albedo_inputs(case), {"albedo": case.files["albedo"]},
                albedo_fallback="MODIS-LANDMAP")


## ------ Clear-sky only, without an image ------

CLEAR_OUTPUTS = ("GHI", "DNI", "CSR")


@pytest.fixture(scope="module")
def clear_home(tmp_path_factory):
    """A home with no image and no image list, as the clear-sky run needs none."""
    return make_home(tmp_path_factory.mktemp("clear_home"))


def run_cli_clearsky(home, files, time=START, **env_overrides):
    env = {**os.environ, "SATELLITE": "mtg", "ALBEDO_FALLBACK": "LANDMAP", "STRICT_INPUTS": "0", "OMP_NUM_THREADS": "4",
           "CLEARSKY_ONLY": "1", "CLEARSKY_TIME": str(time).replace("-", "").replace("T", "").replace(":", "")[:12],
           "AEROSOL_FILE": str(files.get("aerosol", "")), "OZONE_FILE": str(files.get("ozone", "")),
           "WATER_VAPOUR_FILE": str(files.get("water_vapour", "")), "ALBEDO_FILE": str(files.get("albedo", "")),
           **env_overrides}
    return subprocess.run([str(MAGIC), f"{home}/", "vis_06", "0"], cwd=home, env=env, capture_output=True, text=True)


def read_cli_clearsky(home, time=START):
    stamp = str(time).replace("-", "").replace("T", "").replace(":", "")
    out = {}
    for name in CLEAR_OUTPUTS:
        with xr.open_dataset(home / "out" / name / f"{name}{stamp}.nc", mask_and_scale=False) as ds:
            out[name] = ds[name].values[0]
            attrs = dict(ds.attrs)
    return out, attrs


def clearsky(home, time=START, **kwargs):
    return specmagic.clearsky(time, home=home, **kwargs)


@pytest.mark.parametrize("with_inputs", [False, True])
def test_clearsky_cli_and_python_agree(case, clear_home, with_inputs):
    inputs = case.inputs if with_inputs else {}
    files = case.files if with_inputs else {}
    run_cli_clearsky(clear_home, files).check_returncode()
    cli, cli_attrs = read_cli_clearsky(clear_home)
    py = clearsky(clear_home, **inputs)

    for name in CLEAR_OUTPUTS:
        np.testing.assert_array_equal(np.asarray(py[name]), cli[name], err_msg=name)
    assert py.attrs == cli_attrs
    assert set(py.data_vars) == set(CLEAR_OUTPUTS)


def test_clearsky_has_no_cal_and_ghi_is_csr(case, clear_home):
    for path in (clear_home / "out" / "CAL").iterdir():
        path.unlink()
    run_cli_clearsky(clear_home, {}).check_returncode()
    assert not list((clear_home / "out" / "CAL").iterdir())

    py = clearsky(clear_home)
    assert "CAL" not in py
    np.testing.assert_array_equal(py.GHI.values, py.CSR.values)
    assert (py.GHI.values > 0).any() and (py.DNI.values > 0).any()


@pytest.mark.parametrize("when", ["2026-06-21 12:00:00", "2026-06-21 04:00:00", "2026-06-21 19:50:00"])
@pytest.mark.parametrize("with_inputs", [False, True])
def test_clearsky_matches_the_csr_of_the_image_run(case, clear_home, when, with_inputs):
    # The scan time of a pixel is found from its position on the disc, not from its image line,
    # so it differs by less than the time of one line (0.05 s): the CSR agrees to a count, and
    # only a pixel on the edge of night or twilight could change state. At 04:00 and 19:50 the
    # sun is low, so a wrong scan time would be seen
    inputs = case.inputs if with_inputs else {}
    image = case.image.assign_attrs(start_time=when)
    with_image = specmagic.run(image, home=case.home, **inputs)
    clear = clearsky(clear_home, when, **inputs)

    csr, csr_image = clear.CSR.values.astype(int), with_image.CSR.values.astype(int)
    assert np.abs(csr - csr_image).max() <= 1

    invalid, invalid_image = clear.GHI.values == -1, with_image.GHI.values == -1
    assert (invalid != invalid_image).sum() <= 2
    assert ((csr > 0) != (csr_image > 0)).sum() <= 2

    # GHI is CSR where the pixel is valid
    valid = ~invalid & ~invalid_image
    assert np.abs(clear.GHI.values[valid].astype(int) - csr_image[valid]).max() <= 1
    assert clear.attrs == with_image.attrs


def test_clearsky_scan_time_matters(case, clear_home):
    # With the sun low, the 10 minutes of the scan are seen in the result
    early = clearsky(clear_home, "2026-06-21 04:00:00")
    later = clearsky(clear_home, "2026-06-21 04:10:00")
    assert not np.array_equal(early.CSR.values, later.CSR.values)
    assert (early.CSR.values > 0).any()


def test_clearsky_dni_is_not_reduced_by_clouds(case, without_inputs, clear_home):
    clear = clearsky(clear_home)
    day = without_inputs.DNI.values > 0
    assert day.any()
    assert (clear.DNI.values[day] >= without_inputs.DNI.values[day]).all()
    assert (clear.DNI.values[day] > without_inputs.DNI.values[day]).any()


def test_clearsky_inputs_change_the_result(case, clear_home):
    without = clearsky(clear_home)
    with_inputs = clearsky(clear_home, **case.inputs)
    assert not np.array_equal(with_inputs.GHI.values, without.GHI.values)
    assert "aod_usage" in with_inputs.attrs


def test_clearsky_series_is_each_time_in_turn(case, clear_home):
    times = ["2026-06-21T12:00", "2026-06-21T17:00"]
    out = clearsky(clear_home, times)
    assert out.GHI.dims == ("time", "lat", "lon")
    for i, time in enumerate(times):
        np.testing.assert_array_equal(out.GHI.values[i], clearsky(clear_home, time).GHI.values)
    with pytest.raises(ValueError, match="twice"):
        clearsky(clear_home, [times[0], times[0]])


def test_clearsky_is_invalid_beyond_the_limit_and_refuses_what_is_not_visible(clear_home):
    # 75 degrees from the sub-satellite point is 1.3 rad, beyond the limit of 1.2, as for a run
    # with an image; 100 degrees is not visible, which such a run refuses
    py = clearsky(clear_home, grid=(0.0, 2.0, 75.0, 77.0, 1.0))
    assert (py.GHI.values == -1).all()
    with pytest.raises(RuntimeError, match="not visible"):
        clearsky(clear_home, grid=(0.0, 2.0, 100.0, 102.0, 1.0))


@pytest.mark.parametrize("time", ["", "2026062112", "2026-06-21", "202613211200", "202606211260"])
def test_clearsky_cli_refuses_a_bad_time(clear_home, time):
    result = run_cli_clearsky(clear_home, {}, CLEARSKY_TIME=time)
    assert result.returncode != 0
    assert "CLEARSKY_TIME" in result.stderr


## The angle of the full disc, which gives the scan time without an image

def home_with_toml(tmp_path_factory, name, edit):
    """A home like clear_home, with the satellite's .toml changed by edit(text)."""
    home = make_home(tmp_path_factory.mktemp(name))
    (home / "satellites").unlink()
    (home / "satellites").mkdir()
    toml = (REPO / "satellites" / "mtg.toml").read_text()
    changed = edit(toml)
    assert changed != toml
    (home / "satellites" / "mtg.toml").write_text(changed)
    return home


def set_full_disk_angle(value):
    """Edits a toml to give full_disk_angle_rad the value, or to remove it (None)."""
    def edit(text):
        lines = [line for line in text.splitlines(keepends=True) if not line.startswith("full_disk_angle_rad")]
        if value is not None:
            index = next(i for i, line in enumerate(lines) if line.startswith("full_disk_scan_min"))
            lines.insert(index + 1, f"full_disk_angle_rad = {value}\n")
        return "".join(lines)
    return edit


def test_a_correct_full_disk_angle_gives_no_warning(clear_home):
    result = run_cli_clearsky(clear_home, {})
    result.check_returncode()
    assert "Warning" not in result.stdout


def test_missing_full_disk_angle_uses_the_limb_with_a_warning(tmp_path_factory, clear_home):
    home = home_with_toml(tmp_path_factory, "no_angle", set_full_disk_angle(None))
    result = run_cli_clearsky(home, {}, time="2026-06-21T04:00")
    result.check_returncode()
    assert "full_disk_angle_rad" in result.stdout and "Warning" in result.stdout

    # The Earth's limb is a little less than the full disc, so the scan times are a few seconds
    # off: the result is close to the real one, but not the same
    fallback = read_cli_clearsky(home, "2026-06-21T04:00")[0]["CSR"].astype(int)
    real = clearsky(clear_home, "2026-06-21 04:00:00").CSR.values.astype(int)
    assert (fallback != real).any()
    assert np.abs(fallback - real).max() <= 0.02 * real.max()
    np.testing.assert_array_equal(fallback > 0, real > 0)


@pytest.mark.parametrize("value", ["0.0", "-0.3", "0.05", "5.0", '"wide"'])
def test_implausible_full_disk_angle_fails(tmp_path_factory, value):
    home = home_with_toml(tmp_path_factory, "bad_angle", set_full_disk_angle(value))
    with pytest.raises(RuntimeError, match="full_disk_angle_rad"):
        clearsky(home)
    result = run_cli_clearsky(home, {})
    assert result.returncode != 0
    assert "full_disk_angle_rad" in result.stderr


def test_full_disk_angle_that_disagrees_with_the_image_fails(case, tmp_path_factory):
    # A plausible angle, but not the lines x sampling of the image: 2% too large
    home = home_with_toml(tmp_path_factory, "wrong_angle", set_full_disk_angle(0.3174))
    with pytest.raises(RuntimeError, match="does not agree with the image"):
        specmagic.run(case.image, home=home)

    (home / "image_list.txt").write_text((case.home / "image_list.txt").read_text())
    result = subprocess.run([str(MAGIC), f"{home}/", "vis_06", "0"], cwd=home, capture_output=True, text=True,
                            env={**os.environ, "SATELLITE": "mtg", "OMP_NUM_THREADS": "4"})
    assert result.returncode != 0
    assert "does not agree with the image" in result.stderr


def test_full_disk_angle_is_the_lines_times_the_sampling_of_every_resolution():
    # What the .toml says is true of all of its grids, as docs/other_satellites.md describes
    import tomllib
    toml = tomllib.loads((REPO / "satellites" / "mtg.toml").read_text())
    angle = toml["navigation"]["full_disk_angle_rad"]
    for resolution, lines in {"500": 22272, "1000": 11136, "2000": 5568}.items():
        assert angle == pytest.approx(lines * toml["grids"][resolution]["angular_sampling_rad"], rel=1e-6)
