#pragma once 
#include "toml.hpp"
#include "navigation.hpp"
#include <filesystem>
#include <cstdlib>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <unordered_map>


// What a full_disk_angle_rad can plausibly be (rad): a full disc from a geostationary orbit
// spans about 0.3 rad, so anything far from that is a mistake
constexpr double MIN_FULL_DISK_ANGLE_RAD = 0.1;
constexpr double MAX_FULL_DISK_ANGLE_RAD = 1.0;

// How far a given full_disk_angle_rad may be from the full-disc image's lines x sampling (relative).
// MTG's own sources differ by 0.01%; a mistake in the lines or the sampling is far more
constexpr double FULL_DISK_ANGLE_TOLERANCE = 1e-3;

struct Metadata {

    // number of pixels in x and y
    unsigned int num_lines;
    unsigned int num_columns;

    // Defines the origin of the image
    int line_offset;
    int column_offset;

    // get this from the image
    int resolution; // in metres!

    MAGIC_EXACT satellite_radius_km;
    MAGIC_EXACT subsatellite_longitude_deg;
    MAGIC_EXACT full_disk_scan_min;

    // Selected sampling angle for this run
    MAGIC_EXACT angular_sampling_rad;

    int wavelength;

    bool flip_vertical;
    bool flip_horizontal;

    // Available sampling grids for this satellite
    std::unordered_map<int, MAGIC_EXACT> angular_sampling;

    // The angle (rad) that the full disc spans in the north-south scan direction: the number of
    // lines of the full-disc image times angular_sampling_rad of its grid, the same at every
    // resolution. Only used to find the scan time without an image (clear-sky only), see
    // docs/other_satellites.md. Not given: the angle of the Earth's limb is used instead.
    std::optional<MAGIC_EXACT> full_disk_angle_rad;

    // available wavelengths for this satellite
    std::unordered_map<std::string, int> wavelengths;
};

// The name of the satellite from the SATELLITE environment variable, as the CLI gets it
inline std::string satelliteFromEnv() {
    const char* satellite_env = std::getenv("SATELLITE");

    if (satellite_env == nullptr || std::string(satellite_env).empty()) {
        throw std::runtime_error(
            "SATELLITE environment variable is not set");
    }
    return satellite_env;
}

// Reads satellites/<satellite>.toml in the home directory. An empty channel skips the
// channel's wavelength, for when only the navigation is needed
inline Metadata loadMetadata(const std::string& channel, const std::string& satellite, const std::string& home){

    // look for the toml
    std::filesystem::path config_path = std::filesystem::path(home) / "satellites" / (satellite + ".toml");

    // there has to be a toml
    if (!std::filesystem::exists(config_path)) {
        throw std::runtime_error(
            "Satellite configuration file not found: " +
            config_path.string());
    }

    // read the toml
    toml::table config = toml::parse_file(config_path.string());

    Metadata metadata;

    // put the toml values into the metadata struct
    metadata.satellite_radius_km = config["navigation"]["satellite_radius_km"].value_or(0.0);
    {
        auto parsed_lon = config["navigation"]["subsatellite_longitude_deg"].value<MAGIC_EXACT>();
        if (!parsed_lon) {
            throw std::runtime_error(
                "Missing required key 'navigation.subsatellite_longitude_deg' in " +
                config_path.string());
        }
        metadata.subsatellite_longitude_deg = *parsed_lon;
    }
    metadata.full_disk_scan_min = config["navigation"]["full_disk_scan_min"].value_or(0.0);

    // Optional, but if given it must be right: a wrong angle gives wrong scan times, silently
    if (auto node = config["navigation"]["full_disk_angle_rad"]) {
        auto angle = node.value<MAGIC_EXACT>();
        if (!angle || !std::isfinite(*angle) || *angle < MIN_FULL_DISK_ANGLE_RAD || *angle > MAX_FULL_DISK_ANGLE_RAD) {
            throw std::runtime_error(
                "'navigation.full_disk_angle_rad' in " + config_path.string() + " must be a number between "
                + std::to_string(MIN_FULL_DISK_ANGLE_RAD) + " and " + std::to_string(MAX_FULL_DISK_ANGLE_RAD)
                + " (radians): the angle that the full disc spans, the number of lines of the full-disc image "
                "times angular_sampling_rad (see docs/other_satellites.md). Remove it to use the angle of the "
                "Earth's limb instead.");
        }
        metadata.full_disk_angle_rad = *angle;
    }
    
    metadata.flip_horizontal = config["orientation"]["flip_horizontal"].value_or(false);
    metadata.flip_vertical = config["orientation"]["flip_vertical"].value_or(false);

    // to deal with the various possible resolutions
    if (auto* grids = config["grids"].as_table()) {
        for (auto& [key, value] : *grids) {
            int resolution = std::stoi(std::string(key));

            if (auto* grid = value.as_table()) {
                if (auto sampling = (*grid)["angular_sampling_rad"].value<MAGIC_EXACT>()) {
                    metadata.angular_sampling[resolution] = *sampling;
                }
            }
        }
    }

    // to deal with the various possible channels
    if (auto* channels = config["channels"].as_table()) {
        for (auto& [key, value] : *channels) {
            if (auto wavelength = value.value<int>()) {metadata.wavelengths[
                    std::string(key)] = *wavelength;
            }
        }
    }

    // what channel are we using now; none when only the navigation is needed
    metadata.wavelength = 0;
    if (channel.empty()) return metadata;

    auto wavelength_it = metadata.wavelengths.find(channel);

    if (wavelength_it == metadata.wavelengths.end()) {
        throw std::runtime_error("Channel '" + channel + "' is not defined in " + config_path.string());
    }

    metadata.wavelength = wavelength_it->second;

    return metadata;
}