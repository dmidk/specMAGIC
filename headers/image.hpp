#pragma once
#include <algorithm>
#include <string>
#include <fstream>
#include <cassert>
#include <cctype>
#include <cstring>   // std::strncpy, std::strlen
#include <cstdlib>   // std::atoi
#include <netcdf.h>
#include "matrix.hpp"
#include "netcdf.hpp"
#include "helpers.hpp"
#include "satellite_info.hpp"


struct Image {

    Metadata info;

    // Path to the image
    std::string image_name;

    // year, month, day, hour, minute
    DateTime timestamp;

    // False if not explicitly given 
    bool has_timestamp = false;

    // The actual image itself
    Matrix im;

    // Should be called as part of constructor
    void set_timestamp(const DateTime& dt) {
        timestamp = dt;
        has_timestamp = true;
    }

    // Reads one filename from a list file and parses the start timestamp
    bool read_from_list(const std::string& list_path) {
        std::ifstream in(list_path);
        if (!in)
            return false;

        // Read first non-empty line
        while (std::getline(in, image_name)) {
            if (!image_name.empty())
                break;
        }

        if (image_name.empty())
            return false;

        // Expected something like:
        // fill-vis_06-20260504114000-20260504115000-71.nc
        //
        // Parse start timestamp: YYYYMMDDHHMMSS
        std::size_t last_slash = image_name.find_last_of("/\\");
        const std::string& name =
            (last_slash == std::string::npos)
                ? image_name
                : image_name.substr(last_slash + 1);

        std::size_t first_dash  = name.find('-');
        std::size_t second_dash = name.find('-', first_dash + 1);

        if (second_dash == std::string::npos)
            return false;

        std::size_t ts_start = second_dash + 1;

        if (ts_start + 14 > name.size())
            return false;

        DateTime dt;
        if (!parse_datetime(name.substr(ts_start, 14), dt))
            return false;

        set_timestamp(dt);
        return true;
    }

    void initfromFile(const std::string& list_path) {

        // Initialises date time info from a file path
        // the actual image is alloced and filled in later

        bool success = read_from_list(list_path);
        if (!success) printf("Could not read image location information! \n");

        return;

    }

    void readImage(std::string channel, const std::string& satellite, const std::string& home) {

        // Initialise the metadata
        info = loadMetadata(channel, satellite, home);

        // Read the actual image
        int status = parseImage(channel); 

        assert(status < 1 && "Failed to read in satellite image!");

    }

    // The image from memory (the Python API): counts of the full disc, row-major (y, x),
    // laid out as in the files that readImage reads
    void fromArray(const std::string& channel, const std::string& satellite, const std::string& home,
        const MAGIC_INT* counts, int ny, int nx, int resolution, const DateTime& start) {

        info = loadMetadata(channel, satellite, home);
        setGrid(nx, ny, resolution);

        im = Matrix(ny, nx);
        std::copy(counts, counts + static_cast<long>(ny) * nx, im.data());
        set_timestamp(start);
    }

    // No image, for clear-sky only: the satellite's navigation and a start time. The scan time of
    // each pixel then comes from its position on the disc (Satellite::scanFraction)
    void forClearSky(const std::string& satellite, const std::string& home, const DateTime& time) {

        info = loadMetadata("", satellite, home);

        if (!info.full_disk_angle_rad) {
            warnNoFullDiskAngle(satellite);
        }

        set_timestamp(time);
    }

private:
    // Image size, origin and angular sampling, from the size and resolution of the full disc
    void setGrid(int nx, int ny, int resolution) {

        info.num_columns = static_cast<unsigned int>(nx);
        info.num_lines = static_cast<unsigned int>(ny);
        info.column_offset = nx / 2;
        info.line_offset = ny / 2;
        info.resolution = resolution;

        auto it = info.angular_sampling.find(info.resolution);

        if (it == info.angular_sampling.end()) {
            throw std::runtime_error(
                "No angular sampling configured for resolution " +
                std::to_string(info.resolution) + " m");
        }

        info.angular_sampling_rad = it->second;

        // The angle of the full disc is not needed to read an image, but a given one must agree
        // with it: the scan time of a clear-sky run depends on it
        if (info.full_disk_angle_rad) {
            const MAGIC_EXACT image_angle = info.num_lines * info.angular_sampling_rad;
            if (std::abs(image_angle - *info.full_disk_angle_rad) > FULL_DISK_ANGLE_TOLERANCE * image_angle) {
                throw std::runtime_error(
                    "full_disk_angle_rad = " + std::to_string(*info.full_disk_angle_rad) + " in the satellite's "
                    ".toml does not agree with the image: " + std::to_string(info.num_lines) + " lines x "
                    "angular_sampling_rad " + std::to_string(info.angular_sampling_rad) + " = "
                    + std::to_string(image_angle) + ". It is the number of lines of the full-disc image times "
                    "angular_sampling_rad (see docs/other_satellites.md); correct it, or remove it to use the "
                    "angle of the Earth's limb instead.");
            }
        }
    }

    // Said once per run, as a series of images would repeat it
    static void warnNoFullDiskAngle(const std::string& satellite) {

        static bool said = false;
        if (said) return;
        said = true;

        printf("Warning: %s.toml has no navigation.full_disk_angle_rad, so the scan time of each pixel is "
               "estimated from the angle of the Earth's limb, which is a few seconds off. It is the number "
               "of lines of the full-disc image times angular_sampling_rad; see docs/other_satellites.md.\n",
               satellite.c_str());
    }

    // Parses YYYYMMDDHHMM (seconds ignored if present)
    static inline bool parse_datetime(
        const std::string& s,
        DateTime& dt
    ) {
        if (s.size() < 12)
            return false;

        auto to_uint = [](const std::string& v) -> unsigned int {
            unsigned int result = 0;
            for (char c : v) {
                if (!std::isdigit(static_cast<unsigned char>(c)))
                    return 0;
                result = result * 10 + (c - '0');
            }
            return result;
        };

        dt.year   = to_uint(s.substr(0, 4));
        dt.month  = to_uint(s.substr(4, 2));
        dt.day    = to_uint(s.substr(6, 2));
        dt.hour   = to_uint(s.substr(8, 2));
        dt.minute = to_uint(s.substr(10, 2));

        return dt.valid();
    }

    int parseImage(std::string channel) {

        // Note: in general, we avoid size_t for math purposes, because its bytesize is platform dependent. 
        // However the netcdf library expects it. So we use it here.

        // For getting the netcdf info
        int ncid = -1, dimid = -1, varid = -1;
        
        NC_CHECK(nc_open(image_name.c_str(), NC_NOWRITE, &ncid));

        // Read x, y dimension length
        size_t nx = -1, ny = -1;
        NC_CHECK(nc_inq_dimid(ncid, "x", &dimid));
        NC_CHECK(nc_inq_dimlen(ncid, dimid, &nx));

        NC_CHECK(nc_inq_dimid(ncid, "y", &dimid));
        NC_CHECK(nc_inq_dimlen(ncid, dimid, &ny));

        im = Matrix((int)ny, (int)nx);

        // Get the variable id
        NC_CHECK(nc_inq_varid(ncid, channel.c_str(), &varid));

        long long resolution;

        NC_CHECK(nc_get_att_longlong(ncid, varid, "resolution", &resolution));

        // Get the num cols and num lines from the image
        setGrid(static_cast<int>(nx), static_cast<int>(ny), static_cast<int>(resolution));

        
        // Read sat data into short buffer
        NC_CHECK(nc_get_var_short(ncid, varid, im.data()));

        // Buffer to hold time
        char start_time[64] = {0};

        // First, inquire attribute type (string vs char)
        nc_type atype;
        size_t alen;
        NC_CHECK(nc_inq_atttype(ncid, varid, "start_time", &atype));
        NC_CHECK(nc_inq_attlen(ncid, varid, "start_time", &alen));

        if (atype == NC_STRING) {
            // NetCDF allocates memory for NC_STRING attributes
            char* tmp = nullptr;
            NC_CHECK(nc_get_att_string(ncid, varid, "start_time", &tmp));

            if (tmp) {
                std::strncpy(start_time, tmp, sizeof(start_time) - 1);
                start_time[sizeof(start_time) - 1] = '\0';
            }

            NC_CHECK(nc_free_string(1, &tmp));
        }
        else if (atype == NC_CHAR) {
            // Fixed-length character attribute
            const size_t n = std::min(alen, sizeof(start_time) - 1);
            NC_CHECK(nc_get_att_text(ncid, varid, "start_time", start_time));
            start_time[n] = '\0';
        }
        else {
            // Unexpected attribute type
            start_time[0] = '\0';
        }
        if (start_time[0] != '\0') {
            // Expected format: YYYY-MM-DD[T ]HH:MM...

            if (std::strlen(start_time) >= 16 &&
                start_time[4] == '-' &&
                start_time[7] == '-' &&
                (start_time[10] == 'T' || start_time[10] == ' ') &&
                start_time[13] == ':') {
                const int year   = std::atoi(start_time + 0);
                const int month  = std::atoi(start_time + 5);
                const int day    = std::atoi(start_time + 8);
                const int hour   = std::atoi(start_time + 11);
                const int minute = std::atoi(start_time + 14);

                timestamp = DateTime(year, month, day, hour, minute);
                has_timestamp = true;
            }
            else {
                printf("Warning: unrecognised start_time format: %s\n", start_time);
                has_timestamp = false;
            }
        } else {
            printf("Warning: start_time attribute missing or empty\n");
            has_timestamp = false;
        }

        nc_close(ncid);


        return 0;

    }
};
