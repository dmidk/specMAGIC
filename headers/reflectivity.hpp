#pragma once

#include <stdexcept>
#include "constants.hpp"
#include "tables.hpp"
#include "image.hpp"
#include "sun_geometry.hpp"
#include "modis_brdf.hpp"
#include "input_fields.hpp"

using namespace Tables;

namespace Reflectivity {

    int wavelengthToKatoBand(double lambda);

    MAGIC_REAL cloudIndex(MAGIC_REAL radi, MAGIC_REAL rmin, MAGIC_REAL rmax);

    MAGIC_REAL clearSkyIndex(MAGIC_REAL CAL);

    MAGIC_REAL zenithAdjustment(int land, MAGIC_REAL cos_zen);

    MAGIC_REAL zenithAdjustmentVis(int land, MAGIC_REAL sza);

    MAGIC_REAL zenithCorrection(int land_class, MAGIC_REAL cos_zenith_angle);

    void makeAlbedoCorrection(Climate& climatologies, PixelClimate& c, Area a, MAGIC_REAL cos_sza, MAGIC_REAL declination,
        bool input_albedo);

    MAGIC_REAL getSurfaceAlbedo(Climate& climatologies, Area a, GroundAlbedo& alb, int band);

    MAGIC_REAL getBestKatoSurfaceAlbedo(Climate& climatologies, Area a, AlbedoFallback albedo_fallback,
        GroundAlbedo& alb, const ModisBrdf::ModisBrdfAlbedo& modis, const InputFields::Inputs& inputs, int band, MAGIC_REAL cos_sza, MAGIC_REAL fallback_correction,
        MAGIC_REAL noon_correction);

    MAGIC_REAL getBestSatelliteSurfaceAlbedo(Climate& climatologies, Area a, AlbedoFallback albedo_fallback, GroundAlbedo& alb,
        const ModisBrdf::ModisBrdfAlbedo& modis, const InputFields::Inputs& inputs, double wavelength_nm, MAGIC_REAL cos_sza, MAGIC_REAL fallback_correction,
        MAGIC_REAL noon_correction);

}

MAGIC_REAL effectiveCloudAlbedo(Image& img, SolarParameters sun, Climate& climatologies, AlbedoFallback albedo_fallback, GroundAlbedo& alb,
    const ModisBrdf::ModisBrdfAlbedo& modis, const InputFields::Inputs& inputs, Area a, PixelClimate& clim, int line, int col);

// A rough nighttime substitute for CAL (issue #41, nightMAGIC), from the brightness
// temperature difference between the wv_63 and wv_73 channels at this pixel. See Richard
// Mueller's Thunderstorm Nowcasting method: https://doi.org/10.3390/atmos15040499
// Returns a negative value (outside the usual [0, 1]) if either channel has no data at this
// pixel (PSEUDOCAL_NO_DATA_COUNT), rather than the spurious mid-range value their matching
// fill counts would otherwise produce.
MAGIC_REAL pseudoCloudAlbedo(Image& wv63, Image& wv73, int line63, int col63, int line73, int col73);