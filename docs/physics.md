# Some notes on physics

## SpecMAGIC-NOW

This code is a refactor of the SpecMAGIC-Now algorithm produced by Richard Mueller et al. at DWD.

## Rough overview

```mermaid
graph TD 
A[Get atmospheric state, lookup tables] 
A --> B[Get index in lookup table]
B --> C[Calculate solar irradiance for nearest neighbours via modified Lambert-Beer]
C --> D[Interpolate nearest neighbours]
D --> E[Apply correction for absorbers - water vapour and ozone]
E --> F[Apply correction for varying surface albedo]
```

## The spectral method

Previous iterations of SpecMAGIC-Now have worked in broadband, as this was suitable for the satellite at the time (Meteosat First Generation). The legacy code contains the option to swap between broadband and spectral options. This has not been ported forward to the new code.

The MAGIC code calculates irradiance values in bins of Kato wavelength bands. [This article by Kato et al ](https://www.sciencedirect.com/science/article/pii/S0022407398000752)(1999) introduces the bands and the concept behind them.

In principle, it should be possible to to resolve the GHI at arbitrarily small spectral intervals (dependent on sufficient memory). However, spectrally resolved input data are not always easy to find and are often given in the Kato wavelength bands.

## PseudoCAL at night (nightMAGIC)

CAL (effective cloud albedo) is computed from visible-channel reflectance, normalised by the
cosine of the solar zenith angle, so it is meaningless once the sun sets: at night, CAL and
GHI are simply 0 ([issue #41](https://github.com/dmidk/specMAGIC/issues/41)).

`PseudoCAL` is a rough nighttime substitute, output alongside CAL and CSR (0 everywhere but
at night). It follows Richard Mueller's Thunderstorm Nowcasting (TSnow) method, described in
[Mueller et al. 2024](https://doi.org/10.3390/atmos15040499): TSnow normalises the Kelvin
difference between two infrared window/water-vapour channels to a 0-1 range, as a rough proxy
for cloud top height/opacity. Here that is:

```
dBT = BT(wv_63) - BT(wv_73)                 // 6.3 um - 7.3 um, in Kelvin
PseudoCAL = 100 * clip((dBT + 10) / 11, 0, 1)  // same 0-100% scale as CAL
```

TSnow itself uses a wider upper bound (max=4 Kelvin) to emphasise overshooting storm tops; for
a general cloud-albedo proxy, max=1 is used instead, per Richard's recommendation. This is only
a rough proxy: thin cirrus, fog, and optically thin low clouds are often missed.

`wv_63`/`wv_73` are read the same way as the main channel: two extra images of the same scan,
projected onto the output grid per pixel (`src/reflectivity.cpp:pseudoCloudAlbedo`). They are
optional — a run without them leaves PseudoCAL at 0, as before. The CLI takes them as two more
list files, `WV063_LIST`/`WV073_LIST` (env vars, mirroring `cloud_list`); the Python API takes
them as `wv_63`/`wv_73` DataArrays loaded with `calibration="brightness_temperature"` (satpy's
`fci_l1c_nc` reader supports this directly for wv_63/wv_73, so no custom calibration is needed).

If `wv_63`/`wv_73` are a crop that does not cover the whole output grid (e.g. a regional zarr
archive), the pixels outside their coverage pack to the same "no data" count in both channels,
which would otherwise read as a spurious mid-range `dBT` of 0 instead of a safe extreme.
`pseudoCloudAlbedo` checks for this (`PSEUDOCAL_NO_DATA_COUNT`) and reports those pixels as
`CAL_UNDEFINED` (-1, the same `_FillValue` every output variable already uses), rather than a
misleadingly "cloudy" PseudoCAL.

## Land classes

The land class input data use some potentially cryptic codes which are handcoded into the program. The `Reflectivity` namespace contains several arrays that look like the below.

```cpp
static constexpr MAGIC_REAL d[20] = {
    0.40, 0.44, 0.32, 0.39, 0.22,
    0.28, 0.40, 0.47, 0.53, 0.53,
    0.35, 0.41, 0.10, 0.40, 0.10,
    0.40, 0.41, 0.58, 0.10, 0.10
};
```

There are 20 types of land. Each of these entries corresponds to a value of the given class. These are taken directly from the legacy code.

The table below shows the 20 land classes.

| Index | Land type |
|-------|-----------|
| 1 | Evergreen needle forest |
| 2 | Evergreen broadleaf forest |
| 3 | Deciduous needle forest |
| 4 | Deciduous broadleaf forest |
| 5 | Mixed forest |
| 6 | Closed shrubs |
| 7 | Open/shrubs |
| 8 | Woody savannah |
| 9 | Savannah |
| 10 | Grassland |
| 11 | Wetland |
| 12 | Cropland |
| 13 | Urban |
| 14 | Crop mosaic |
| 15 | Antarctic snow |
| 16 | Barren/desert |
| 17 | Ocean water |
| 18 | Tundra |
| 19 | Fresh snow |
| 20 | Sea ice |

