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


## ------ PseudoCAL at night, from wv_63/wv_73 (issue #41, nightMAGIC) ------

NIGHT_START = np.datetime64("2026-06-21T00:00")


def make_wv(value, channel, start=NIGHT_START):
    """A full disc of brightness temperature, constant at value Kelvin."""
    bt = np.full((PIXELS, PIXELS), value, dtype=np.float32)
    return xr.DataArray(bt, dims=("y", "x"), name=channel,
                        attrs={"resolution": RESOLUTION, "calibration": "brightness_temperature",
                               "start_time": str(start).replace("T", " ") + ":00"})


def make_night_image():
    """The same image as make_image, at midnight, so every pixel is night."""
    return make_image().assign_attrs(start_time=str(NIGHT_START).replace("T", " ") + ":00")


@pytest.fixture(scope="module")
def night_case(tmp_path_factory):
    """A home with a midnight image, over the same grid as case."""
    home = make_home(tmp_path_factory.mktemp("night_home"))
    image = make_night_image()
    image_path = specmagic.write_image(image, home)
    (home / "image_list.txt").write_text(f"{image_path}\n")
    return SimpleNamespace(home=home, image=image)


def write_wv_list(home, value, channel, list_name):
    """A wv_63/wv_73 image file and the list file naming it, as the CLI expects."""
    path = specmagic.write_image(make_wv(value, channel), home)
    list_path = home / list_name
    list_path.write_text(f"{path}\n")
    return list_path


def test_night_pseudocal_cli_and_python_agree(night_case):
    wv63_list = write_wv_list(night_case.home, 255.0, "wv_63", "wv63_list.txt")   # dBT = -5
    wv73_list = write_wv_list(night_case.home, 260.0, "wv_73", "wv73_list.txt")

    env = {**os.environ, "SATELLITE": "mtg", "ALBEDO_FALLBACK": "LANDMAP", "STRICT_INPUTS": "0",
           "OMP_NUM_THREADS": "4", "WV063_LIST": str(wv63_list), "WV073_LIST": str(wv73_list)}
    subprocess.run([str(MAGIC), f"{night_case.home}/", "vis_06", "0"], cwd=night_case.home, env=env, check=True,
                   stdout=subprocess.DEVNULL)

    stamp = str(NIGHT_START).replace("-", "").replace("T", "").replace(":", "")
    with xr.open_dataset(night_case.home / "out" / "CAL" / f"PseudoCAL{stamp}.nc", mask_and_scale=False) as ds:
        cli_pseudo_cal = ds["PseudoCAL"].values[0]

    py = specmagic.run(night_case.image, wv_63=make_wv(255.0, "wv_63"), wv_73=make_wv(260.0, "wv_73"),
                       home=night_case.home)

    np.testing.assert_array_equal(py.PseudoCAL.values, cli_pseudo_cal)
    assert (py.PseudoCAL.values == 45).all()
    assert (py.GHI.values == 0).all()
    assert (py.CAL.values == 0).all()


def test_night_pseudocal_without_ir_stays_zero(night_case):
    py = specmagic.run(night_case.image, home=night_case.home)
    assert (py.PseudoCAL.values == 0).all()


def test_pseudocal_is_zero_by_day(case):
    py = specmagic.run(case.image, wv_63=make_wv(255.0, "wv_63", START), wv_73=make_wv(260.0, "wv_73", START),
                       home=case.home)
    assert (py.PseudoCAL.values == 0).all()


@pytest.mark.parametrize("bt63, bt73, expected", [
    (230.0, 260.0, 0),    # dBT = -30, clipped to the minimum
    (250.0, 260.0, 0),    # dBT = -10, exactly the minimum bound
    (255.0, 260.0, 45),   # dBT = -5, midway through the linear regime
    (261.0, 260.0, 100),  # dBT = 1, exactly the maximum bound
    (262.0, 260.0, 100),  # dBT = 2, clipped to the maximum
])
def test_pseudocal_formula_bounds(night_case, bt63, bt73, expected):
    py = specmagic.run(night_case.image, wv_63=make_wv(bt63, "wv_63"), wv_73=make_wv(bt73, "wv_73"),
                       home=night_case.home)
    assert (py.PseudoCAL.values == expected).all()


def test_pseudocal_is_undefined_without_data(night_case):
    # A missing pixel packs to the same count in both channels, so their difference would
    # otherwise be spuriously 0 (mid-range), rather than a safe "no data" sentinel
    nodata = xr.DataArray(np.full((PIXELS, PIXELS), np.nan, dtype=np.float32), dims=("y", "x"), name="wv_63",
                          attrs={"resolution": RESOLUTION, "calibration": "brightness_temperature",
                                 "start_time": str(NIGHT_START).replace("T", " ") + ":00"})
    py = specmagic.run(night_case.image, wv_63=nodata, wv_73=make_wv(260.0, "wv_73"), home=night_case.home)
    assert (py.PseudoCAL.values == -1).all()


def test_wv63_and_wv73_must_be_given_together(night_case):
    with pytest.raises(ValueError, match="wv_63 and wv_73 must be given together"):
        specmagic.run(night_case.image, wv_63=make_wv(255.0, "wv_63"), home=night_case.home)
