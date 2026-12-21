#pragma once

#include <stdexcept>
#include <string>
#include <array>
#include <cmath>
#include "constants.hpp"
#include "types.hpp"
#include "satellite_info.hpp"
#include "navigation.hpp"

namespace Satellite {

    MAGIC_EXACT calcObsTime(unsigned int line, Metadata info, DateTime time);

    // Scan time without an image: from the fraction of the full disc scanned before a pixel
    // (see scanFraction), as calcObsTime does from its line
    MAGIC_EXACT calcObsTimeFromFraction(MAGIC_EXACT scan_fraction, const Metadata& info, DateTime time);

    // The angle that the full disc spans: the given full_disk_angle_rad, else the Earth's limb
    MAGIC_EXACT fullDiskAngle(const Metadata& info);

    // The fraction (0 to 1) of the full disc that the satellite has scanned when it reaches a
    // point, from the south: line / num_lines of the point in an image, without needing the
    // image. Throws if the point is not visible from the satellite, as geo2Image does.
    MAGIC_EXACT scanFraction(MAGIC_EXACT lat_rad, MAGIC_EXACT lon_rad, const Metadata& metadata);

    int flipVertical(int line, int height);

    int flipHorizontal(int col, int width);

    void geo2Image(MAGIC_EXACT lat_rad, MAGIC_EXACT lon_rad, Metadata& metadata,
        unsigned int& col, unsigned int& line);


}