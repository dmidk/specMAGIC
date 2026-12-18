#include <stdio.h>
#include <omp.h>
#include <string>
#include <cstdlib>
#include <stdexcept>
#include <fstream>
#include "../headers/types.hpp"
#include "../headers/read.hpp"
#include "../headers/image.hpp"
#include "../headers/helpers.hpp"
#include "../headers/run.hpp"


int main(int argc, char* argv[]) {

    // Start the timer
    double start_time = omp_get_wtime();

    int threads;

    // get the thread count from environment
    #pragma omp parallel
    {
        threads = omp_get_num_threads();
    }

    // Safety check
    if (argc != 4) {
        fprintf(stderr,
            "Usage: %s <home-directory> <channel> <timer-flag>\n"
            "Expected exactly 3 input arguments, but received %d.\n"
            "Example: %s /path/to/home ir_105 1\n",
            argv[0], argc - 1, argv[0]);
        return 1;
    }

    // Home directory same as in the driver script
    std::string home = argv[1];
    std::string channel = argv[2];     // the mtg channel
    bool timer = std::stoi(argv[3]) != 0;

    // Get setup from the configuration file
    Config c = loadConfig("magic-config.asc", home);

    // Clear-sky only: no satellite image, just the time given in CLEARSKY_TIME (YYYYMMDDHHMM, UTC)
    // and the resolution of the images to match in CLEARSKY_RESOLUTION (m, default 1000)
    const bool clear_sky = envFlag("CLEARSKY_ONLY");
    const SkyMode mode = clear_sky ? SkyMode::Clear : SkyMode::Cloudy;

    // Read in the actual satellite image and its metadata
    Image img;
    if (clear_sky) {
        std::string when = envString("CLEARSKY_TIME");
        if (when.size() != 12 || when.find_first_not_of("0123456789") != std::string::npos) {
            fprintf(stderr, "CLEARSKY_ONLY needs CLEARSKY_TIME as YYYYMMDDHHMM (UTC), got '%s'.\n", when.c_str());
            return 1;
        }
        DateTime time(std::stoi(when.substr(0, 4)), std::stoi(when.substr(4, 2)), std::stoi(when.substr(6, 2)),
            std::stoi(when.substr(8, 2)), std::stoi(when.substr(10, 2)));
        if (!time.valid() || time.month < 1 || time.day < 1) {
            fprintf(stderr, "CLEARSKY_TIME '%s' is not a valid time.\n", when.c_str());
            return 1;
        }
        std::string resolution_text = envString("CLEARSKY_RESOLUTION");
        if (resolution_text.empty()) resolution_text = "1000";
        if (resolution_text.find_first_not_of("0123456789") != std::string::npos) {
            fprintf(stderr, "CLEARSKY_RESOLUTION must be a number of metres, got '%s'.\n", resolution_text.c_str());
            return 1;
        }
        img.forClearSky(satelliteFromEnv(), home, time, std::stoi(resolution_text));
    } else {
        img.initfromFile(c.path+c.cloud_list);
        img.readImage(channel, satelliteFromEnv(), home);
    }

    AlbedoFallback albedo_fallback = albedoFallbackFromEnv();

    // Optional input fields on the output grid, one NetCDF file per table
    InputFields::Paths paths;
    paths.aerosol = envString("AEROSOL_FILE");
    paths.ozone = envString("OZONE_FILE");
    paths.water_vapour = envString("WATER_VAPOUR_FILE");
    paths.albedo = envString("ALBEDO_FILE");

    Geography geo = outputGrid(c, img.info.subsatellite_longitude_deg);

    InputFields::Inputs inputs;
    inputs.request.strict = envFlag("STRICT_INPUTS");
    inputs.load(paths, geo);
    inputs.check();

    MagicTables tables(c, img.info.subsatellite_longitude_deg, img.timestamp.month,
        albedo_fallback == AlbedoFallback::MODIS);
    MagicRun run = runMagic(c, img, geo, tables, albedo_fallback, inputs, mode);

    // Output information to file, recording which input fields were used
    run.radiation.toFile(img.timestamp, geo, c, run.attributes);

    // Stop the timer
    double end_time = omp_get_wtime();

    // Only writeout a time if we ask for it
    if (timer) {

        std::ofstream tdat(home+"time.txt", std::ios_base::app);
        tdat << threads << " " << run.loop_seconds << " " << end_time - start_time << std::endl;
        tdat.close();

    }

    printf("Magic finished! Took %.1f seconds. \n", end_time - start_time);



    return 0;

}
