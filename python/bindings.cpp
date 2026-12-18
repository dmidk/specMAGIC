// The Python module specmagic._magic: one run of magic with the image and the input fields
// given from memory, through the same runMagic as the CLI. The Python package (specmagic)
// prepares the arrays; see python/specmagic/__init__.py.

#include <cstdint>
#include <cstdio>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include "../headers/read.hpp"
#include "../headers/run.hpp"

namespace py = pybind11;

using Counts = py::array_t<MAGIC_INT, py::array::c_style | py::array::forcecast>;
using Values = py::array_t<float, py::array::c_style | py::array::forcecast>;
using Grid = std::tuple<int, int, float, float, float>;

static py::array_t<MAGIC_INT> toNumpy(const Matrix& m) {
    py::array_t<MAGIC_INT> out({m.rows(), m.cols()});
    std::copy(m.data(), m.data() + static_cast<long>(m.rows()) * m.cols(), out.mutable_data());
    return out;
}

static py::array_t<MAGIC_EXACT> toNumpy(const MAGIC_EXACT* values, unsigned int n) {
    py::array_t<MAGIC_EXACT> out(n);
    std::copy(values, values + n, out.mutable_data());
    return out;
}

// The config, with the output grid replaced if one is given
static Config config(const std::string& home, const std::optional<Grid>& grid) {
    Config c = loadConfig("magic-config.asc", home);
    if (grid) {
        std::tie(c.latdim, c.londim, c.latbegin, c.lonbegin, c.dxy) = *grid;
    }
    return c;
}

// The lat/lon axes of the output grid, onto which Python regrids the input fields
static py::tuple outputGridAxes(const std::string& home, const std::string& satellite, std::optional<Grid> grid) {
    Config c = config(home, grid);
    Geography geo = outputGrid(c, loadMetadata("", satellite, home).subsatellite_longitude_deg);
    return py::make_tuple(toNumpy(geo.lat, geo.nlat), toNumpy(geo.lon, geo.nlon));
}

// magic for one image after another, as for a series: the config, and the tables of the month
// of the last image, read again only when the month changes
struct Session {
    std::string home, satellite;
    AlbedoFallback albedo_fallback;      // the albedo where there is no albedo input
    Config c;
    std::unique_ptr<MagicTables> tables;

    Session(const std::string& home, const std::string& satellite, const std::string& fallback_name,
        std::optional<Grid> grid)
        : home(home), satellite(satellite), albedo_fallback(parseAlbedoFallback(fallback_name)),
          c(config(home, grid)) {}

    py::dict run(const std::string& channel, Counts counts, int resolution, std::tuple<int, int, int, int, int> start,
        const std::map<std::string, std::pair<Values, std::string>>& fields,
        const std::map<std::string, std::string>& problems, bool strict);

    // Clear-sky only, with no image: GHI, DNI and CSR at the given time, for the lines and scan
    // times of an image of the given resolution
    py::dict runClearSky(std::tuple<int, int, int, int, int> start, int resolution,
        const std::map<std::string, std::pair<Values, std::string>>& fields,
        const std::map<std::string, std::string>& problems, bool strict);

private:
    // What both runs do once the image is made
    py::dict finish(Image& img, SkyMode mode, const std::map<std::string, std::pair<Values, std::string>>& fields,
        const std::map<std::string, std::string>& problems, bool strict);
};

py::dict Session::run(const std::string& channel, Counts counts, int resolution,
    std::tuple<int, int, int, int, int> start,
    const std::map<std::string, std::pair<Values, std::string>>& fields,
    const std::map<std::string, std::string>& problems, bool strict) {

    if (counts.ndim() != 2) throw std::invalid_argument("the image must be 2-D (y, x)");

    Image img;
    auto [year, month, day, hour, minute] = start;
    img.fromArray(channel, satellite, home, counts.data(), static_cast<int>(counts.shape(0)),
        static_cast<int>(counts.shape(1)), resolution, DateTime(year, month, day, hour, minute));

    return finish(img, SkyMode::Cloudy, fields, problems, strict);
}

py::dict Session::runClearSky(std::tuple<int, int, int, int, int> start, int resolution,
    const std::map<std::string, std::pair<Values, std::string>>& fields,
    const std::map<std::string, std::string>& problems, bool strict) {

    Image img;
    auto [year, month, day, hour, minute] = start;
    img.forClearSky(satellite, home, DateTime(year, month, day, hour, minute), resolution);

    return finish(img, SkyMode::Clear, fields, problems, strict);
}

py::dict Session::finish(Image& img, SkyMode mode,
    const std::map<std::string, std::pair<Values, std::string>>& fields,
    const std::map<std::string, std::string>& problems, bool strict) {

    Geography geo = outputGrid(c, img.info.subsatellite_longitude_deg);

    // The given fields, and those that Python could not put on the output grid, recorded
    // as the CLI records its files
    InputFields::Inputs inputs;
    inputs.request.strict = strict;
    for (const auto& [name, message] : problems) {
        inputs.refuse(name, message);
    }
    for (const auto& [name, field] : fields) {
        const Values& values = field.first;
        if (values.ndim() != 2) throw std::invalid_argument("input " + name + " must be 2-D (lat, lon)");
        inputs.set(name, values.data(), static_cast<int>(values.shape(0)), static_cast<int>(values.shape(1)),
            field.second, geo);
    }
    std::fflush(stdout);
    inputs.check();


    MagicRun result = [&] {
        py::gil_scoped_release release;
        if (!tables || tables->month != img.timestamp.month) {
            tables.reset();     // frees the tables of the last month before reading the next
            tables = std::make_unique<MagicTables>(c, img.info.subsatellite_longitude_deg, img.timestamp.month,
                albedo_fallback == AlbedoFallback::MODIS);
        }
        return runMagic(c, img, geo, *tables, albedo_fallback, inputs, mode);
    }();

    // magic reports with printf; flush it now, so that it appears with the run in Python
    // (e.g. in a notebook or under pytest) rather than when the process exits
    std::fflush(stdout);

    py::dict attributes;
    for (const auto& [key, value] : result.attributes) attributes[py::str(key)] = value;

    // The day pixel counts behind each usage attribute, so that a series can be summed
    py::dict usage;
    auto tally = [](const InputFields::Tally& t) {
        return py::make_tuple(t.input, t.climatology, t.clipped, t.water);
    };
    if (inputs.request.aerosol) usage["aod_usage"] = tally(result.usage.aod);
    if (inputs.request.ozone) usage["o3_usage"] = tally(result.usage.o3);
    if (inputs.request.water_vapour) usage["h2o_usage"] = tally(result.usage.h2o);
    if (inputs.request.albedo) usage["albedo_usage"] = tally(result.usage.albedo);

    py::dict out;
    out["GHI"] = toNumpy(result.radiation.GHI);
    out["DNI"] = toNumpy(result.radiation.DNI);
    if (mode == SkyMode::Cloudy) out["CAL"] = toNumpy(result.radiation.CAL);
    out["CSR"] = toNumpy(result.radiation.CSR);
    out["lat"] = toNumpy(geo.lat, geo.nlat);
    out["lon"] = toNumpy(geo.lon, geo.nlon);
    out["attributes"] = attributes;
    out["usage"] = usage;
    out["loop_seconds"] = result.loop_seconds;
    return out;
}

PYBIND11_MODULE(_magic, m) {
    m.doc() = "specMAGIC's C++ core; use specmagic.run instead of calling this directly";
    py::class_<Session>(m, "Session")
        .def(py::init<const std::string&, const std::string&, const std::string&, std::optional<Grid>>(),
            py::arg("home"), py::arg("satellite"), py::arg("albedo_fallback"), py::arg("grid"))
        .def("run", &Session::run, py::arg("channel"), py::arg("counts"), py::arg("resolution"),
            py::arg("start"), py::arg("fields"), py::arg("problems"), py::arg("strict"))
        .def("run_clearsky", &Session::runClearSky, py::arg("start"), py::arg("resolution"), py::arg("fields"),
            py::arg("problems"), py::arg("strict"));
    m.def("usage_summary",
        [](uint64_t input, uint64_t climatology, uint64_t clipped, uint64_t water,
           std::optional<std::string> albedo_fallback) {
            // albedo_fallback: that of the run, for the albedo usage; None for the other inputs
            const char* fallback = nullptr;
            if (albedo_fallback) fallback = InputFields::Inputs::albedoFallback(parseAlbedoFallback(*albedo_fallback));
            return InputFields::Inputs::summary(InputFields::Tally{input, climatology, clipped, water}, fallback);
        },
        py::arg("input"), py::arg("climatology"), py::arg("clipped"), py::arg("water"), py::arg("albedo_fallback"));
    m.def("output_grid", &outputGridAxes, py::arg("home"), py::arg("satellite"), py::arg("grid"));
}
