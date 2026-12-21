## To run the code with other satellite data 

As above, it is necessary to first set up the python environment and necessary plugins. 

As above, 
```bash
git clone [url]
uv sync
```
will set up the python environment and necessary plugins. 

There are several other steps first needed in order to run the code on data from other satellites.


### 1. The driver script

A new driver script must be created. The current one, `mtg.sh`, contains lots of MTG-exclusive things. It would be beneficial to copy this to a new script e.g. `msg.sh` and give the directories new names accordingly. 

The driver script also accepts the viewing channel as an input arg, and will reject those channels that do not correspond to MTG channels. The list of accepted channels must be updated. There may be other things also in `mtg.sh` that do not translate -- the intention was never to be able to reuse this script for other satellites, but to create a new script for each.

The driver script sets an env variable which specifies the satellite being used. 

```bash
export SATELLITE=mtg
```

This tells the specMAGIC to search for a config file `mtg.toml`. A new `.toml` will be needed, see below, but remember also to change this export statement.

The driver script defines the `$EXTENT`, which is the plotting extent used by the pre- and post-processing routines to make maps of the data. When modifying the driver script, make sure that the desired plotting `$EXTENT` is set to the region of interest.

### 2. Input data

SpecMAGIC is expecting a single `*.nc` file containing the entire image for a given timestep. This file is expected to only contain a single channel. The preprocessing step in the demo version (which calls `extract.py`) will extract the `.zip` test data and produce this single `.nc` file. For differing data storage or file formats, additional preprocessing may be required.

The input to specMAGIC needs to be a single file containing a single channel. 

### 3. Satellite information 

specMAGIC will extract the image size and horizontal resolution directly from the file itself. No need to supply the number of pixels, etc. 

The user needs to gather the following information:
- Satellite distance in kilometres (`satellite_radius_km`). This is the **geostationary radius**, i.e. the height of the satellite above ground plus the equatorial Earth radius.
- Subsatellite longitude in degrees (`subsatellite_longitude_deg`) in the `[navigation]` section of the satellite TOML.
- The list of channel names and the wavelengths they correspond to (`[channels]`)
- Number of minutes it takes to scan the entire image (`full_disk_scan_min`)
- The grid sampling angle in radians. For MTG this was found in the [EUMETSAT FCI level 1C user guide documentation.](https://user.eumetsat.int/resources/user-guides/mtg-fci-level-1c-data-guide) 

All of the above are hard requirements. A further value, the angle of the full disc (`full_disk_angle_rad`, the number of full-disc lines times the sampling angle), is optional but needed for good clear-sky-only runs; see [the angle of the full disc](#the-angle-of-the-full-disc-full_disk_angle_rad).

The code **also** assumes that the origin (phrased in the EUMETSAT documentation as line and column offset) is in the exact centre of the image. This may or may not be the case for other satellites. This assumption is made in `parseImage()`, where the exact centre is chosen.

```cpp
info.column_offset = static_cast<int>(nx / 2);
info.line_offset = static_cast<int>(ny / 2);
```

If the origin is for some reason not the centre of the image, the user should exercise caution.

### 4. Setting up to run

Under `satellites/`, there exists a file `mtg.toml`. To use a new satellite, a new `.toml` must be created containing all of this above information. See the existing `mtg.toml` for inspiration. 

Any channel which specMAGIC is intended to run on and its wavelength should be included in the list. If the satellite has channels at varying resolutions, all of these resolutions and their accompanying grid sampling angular distance must be listed.

For example,

```bash
[grids."1000"]
angular_sampling_rad = 2.7943576e-5
```

refers to 1km resolution at nadir and its corresponding grid sampling angle. Note that the spatial resolution in use -- in this case 1 km -- will be extracted directly from the `netcdf` file. This bit here is to translate the distance-resolution 1 km to the angular grid sampling distance shown above, which varies between satellites.

#### The angle of the full disc (`full_disk_angle_rad`)

Running for clear sky only (`mtg.sh --clearsky-only`, `specmagic.clearsky`) has no image to take each pixel's scan time from, so the scan time is found from where the pixel lies on the disc: the fraction of the full disc that the satellite has scanned when it reaches the pixel, times `full_disk_scan_min`. For this specMAGIC needs the **angle that the full disc spans in the north-south scan direction**, in radians, in the `[navigation]` section:

```toml
[navigation]
full_disk_angle_rad = 0.3111797
```

It is a property of the instrument, and the same at every resolution: **the number of lines of the full-disc image times the grid sampling angle (`angular_sampling_rad`) of that grid**. For MTG: 11136 × 2.7943576e-5 = 5568 × 5.5887153e-5 = 22272 × 1.3971788e-5 = 0.3111797 rad (17.83°).

To find it for another satellite:
1. Take the number of lines of the full-disc image at one resolution, from the product documentation, or as the `y` dimension of a full-disc file (not a crop). For MTG, 1 km images have 11136 lines.
2. Take the `angular_sampling_rad` of that same grid, which you need for the `[grids]` section anyway.
3. Multiply them. Using the other resolutions of the satellite gives the same number, which is a good check.

For MTG the raw level 1c files confirm it: the projection coordinate `y` has `add_offset = -0.1556038` and `scale_factor = 2.79435763e-05`, so the disc runs from -0.1556 to +0.1556 rad.

The value is optional, and checked:
- **Missing:** the angle of the Earth's limb, `2·asin(equatorial radius / satellite_radius_km)`, is used instead, and a warning is printed. The limb is a little smaller than the full disc, so for MTG (0.3037 rad against 0.3112 rad) the scan time of a pixel is up to about 5 s off.
- **Wrong:** a value that is not a number between 0.1 and 1 rad stops the run with an error. In a run with an image, a value that differs from the image's lines times `angular_sampling_rad` by more than 0.1% stops the run too, with an error that says so. The value only matters for clear-sky-only runs, but is checked in every run.

Even with the correct value, the scan time of a pixel is an approximation that assumes that the satellite scans at a constant rate from the south to the north of the disc. Using the acquisition times of the raw MTG data, it is within about 15 s over the output grid, and about 11 s too late in Denmark. This is the same approximation as the runs with an image make from the image line, so the two agree to within 0.05 s.

Follow the `readme.md` for instructions to specify the satellite data file path and run in non-demo mode.

### The Python package

The Python package `specmagic` brings the image to the counts on the full disc that magic reads in `python/specmagic/_mtg.py`, which is specific to MTG/FCI: its calibration, the size of its full disc in pixels, and its file names. Another satellite needs a module like it, with the same functions `image_counts(image)` and `write_image(image, directory)`, listed in `IMAGES` in `python/specmagic/__init__.py`. Until then, `specmagic.run(image, satellite="msg")` raises a `NotImplementedError` saying which satellites it can read.

### 5. Hardware

The driver script specifies that specMAGIC should use 8 threads/cores in parallel, which are available on generally any laptop computer. If running on a larger setup, there may be more available. Change the number of tweaks by altering 

```bash
export OMP_NUM_THREADS=8
```

Additional speedup should not be expected beyond 64 threads.

### 6. Geography 

See the [readme](https://github.com/dmidk/specMAGIC/blob/main/README.md) for notes on changing the simulated geographic area. 
