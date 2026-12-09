#include "core/io/recording.hpp"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <stdexcept>
#include <utility>

#include "core/grid/sampling.hpp"
#include "core/io/ply.hpp"
#include "core/simulation.hpp"

namespace sfs {
namespace {

constexpr char magic[4] = {'S', 'F', 'S', 'F'};
constexpr std::uint32_t formatVersion = 1;

template <typename T>
void put(std::ostream& out, const T& value) {
    out.write(reinterpret_cast<const char*>(&value), sizeof(T));
}

template <typename T>
T get(std::istream& in, const std::filesystem::path& path) {
    T value{};
    in.read(reinterpret_cast<char*>(&value), sizeof(T));
    if (!in) throw std::runtime_error("unexpected end of " + path.string());
    return value;
}

Index expectedCount(const MacGrid& grid, FieldLocation location) {
    switch (location) {
        case FieldLocation::Cell:
            return grid.cellCount();
        case FieldLocation::Node:
            return grid.nodeCount();
        case FieldLocation::Face:
            return grid.faceCount();
        case FieldLocation::Edge:
            return grid.edgeCount();
        case FieldLocation::Particle:
            return -1;
    }
    return -1;
}

FrameField scalarField(std::string name, FieldLocation location, const VecX& values) {
    FrameField field{std::move(name), location, 1, {}};
    field.values.reserve(static_cast<std::size_t>(values.size()));
    for (Index i = 0; i < values.size(); ++i) field.values.push_back(static_cast<float>(values[i]));
    return field;
}

FrameField particleField(std::string name, const std::vector<Vec3>& vectors) {
    FrameField field{std::move(name), FieldLocation::Particle, 3, {}};
    field.values.reserve(3 * vectors.size());
    for (const Vec3& v : vectors)
        for (int a = 0; a < 3; ++a) field.values.push_back(static_cast<float>(v[a]));
    return field;
}

VecX toVecX(const FrameField& field) {
    VecX values(static_cast<Index>(field.values.size()));
    for (Index i = 0; i < values.size(); ++i) values[i] = field.values[i];
    return values;
}

std::vector<Vec3> toVec3s(const FrameField& field) {
    std::vector<Vec3> vectors(field.values.size() / 3);
    for (std::size_t p = 0; p < vectors.size(); ++p)
        vectors[p] = Vec3(field.values[3 * p], field.values[3 * p + 1], field.values[3 * p + 2]);
    return vectors;
}

Frame emptyFrame(const FluidState& state, Real time, Index step) {
    Frame frame;
    frame.resolution = state.grid.resolution();
    frame.cellSize = state.grid.cellSize();
    frame.origin = state.grid.origin();
    frame.time = time;
    frame.step = step;
    return frame;
}

std::filesystem::path framePath(const std::filesystem::path& directory, Index frame) {
    char name[32];
    std::snprintf(name, sizeof name, "frame_%05lld.sfsf", static_cast<long long>(frame));
    return directory / "frames" / name;
}

const char* transportName(TransportType type) {
    switch (type) {
        case TransportType::SemiLagrangian:
            return "semi-lagrangian";
        case TransportType::Flip:
            return "flip";
        case TransportType::NarrowBandFlip:
            return "narrow-band flip";
    }
    return "unknown";
}

const char* projectorName(ProjectorType type) {
    switch (type) {
        case ProjectorType::Pressure:
            return "pressure";
        case ProjectorType::StreamFunction:
            return "stream-function";
    }
    return "unknown";
}

void writeManifest(const std::filesystem::path& path, const Simulation& simulation,
                   Real framesPerSecond) {
    const MacGrid& grid = simulation.state().grid;
    const SimulationSettings& settings = simulation.settings();
    std::ofstream manifest(path);
    if (!manifest) throw std::runtime_error("cannot write " + path.string());

    manifest << "{\n"
             << "  \"format\": \"sfs-recording\",\n"
             << "  \"version\": " << formatVersion << ",\n"
             << "  \"scene\": \"" << simulation.scene().name << "\",\n"
             << "  \"transport\": \"" << transportName(settings.transport) << "\",\n"
             << "  \"projector\": \"" << projectorName(settings.projector) << "\",\n"
             << "  \"framesPerSecond\": " << framesPerSecond << ",\n"
             << "  \"startTime\": " << simulation.time() << ",\n"
             << "  \"resolution\": [" << grid.resolution()[0] << ", " << grid.resolution()[1]
             << ", " << grid.resolution()[2] << "],\n"
             << "  \"cellSize\": " << grid.cellSize() << ",\n"
             << "  \"origin\": [" << grid.origin()[0] << ", " << grid.origin()[1] << ", "
             << grid.origin()[2] << "],\n"
             << "  \"staticFile\": \"static.sfsf\",\n"
             << "  \"framePattern\": \"frames/frame_%05d.sfsf\",\n"
             << "  \"maxDt\": " << settings.maxDt << ",\n"
             << "  \"cflNumber\": " << settings.cflNumber << ",\n"
             << "  \"gravity\": [" << settings.gravity[0] << ", " << settings.gravity[1] << ", "
             << settings.gravity[2] << "]\n"
             << "}\n";
}

}

const FrameField* Frame::find(const std::string& name) const {
    for (const FrameField& field : fields)
        if (field.name == name) return &field;
    return nullptr;
}

Frame captureDynamicFields(const FluidState& state, Real time, Index step) {
    Frame frame = emptyFrame(state, time, step);
    frame.fields.push_back(scalarField("liquidPhi", FieldLocation::Cell, state.liquidPhi));
    frame.fields.push_back(scalarField("u", FieldLocation::Face, state.u));
    if (state.psi.size() == state.grid.edgeCount())
        frame.fields.push_back(scalarField("psi", FieldLocation::Edge, state.psi));
    frame.fields.push_back(particleField("particles.position", state.particles.positions));
    frame.fields.push_back(particleField("particles.velocity", state.particles.velocities));
    if (!state.rigidBodies.empty()) {
        frame.fields.push_back(scalarField("solidPhi", FieldLocation::Node, state.solidPhi));
        frame.fields.push_back(
            scalarField("openFaceFractions", FieldLocation::Face, state.openFaceFractions));
    }
    return frame;
}

Frame captureStaticFields(const FluidState& state) {
    Frame frame = emptyFrame(state, 0, 0);
    if (state.rigidBodies.empty()) {
        frame.fields.push_back(scalarField("solidPhi", FieldLocation::Node, state.solidPhi));
        frame.fields.push_back(
            scalarField("openFaceFractions", FieldLocation::Face, state.openFaceFractions));
    } else {
        frame.fields.push_back(
            scalarField("solidPhi", FieldLocation::Node, state.staticSolidPhi));
        frame.fields.push_back(scalarField("openFaceFractions", FieldLocation::Face,
                                           computeOpenFaceFractions(state.grid,
                                                                    state.staticSolidPhi)));
    }
    return frame;
}

void applyFrame(const Frame& frame, FluidState& state) {
    const MacGrid grid(frame.resolution, frame.cellSize, frame.origin);
    if (state.grid.resolution() != grid.resolution() || state.grid.cellSize() != grid.cellSize() ||
        state.grid.origin() != grid.origin())
        state.allocate(grid);

    for (const FrameField& field : frame.fields) {
        if (field.name == "liquidPhi")
            state.liquidPhi = toVecX(field);
        else if (field.name == "u")
            state.u = toVecX(field);
        else if (field.name == "psi")
            state.psi = toVecX(field);
        else if (field.name == "solidPhi")
            state.solidPhi = toVecX(field);
        else if (field.name == "openFaceFractions")
            state.openFaceFractions = toVecX(field);
        else if (field.name == "particles.position")
            state.particles.positions = toVec3s(field);
        else if (field.name == "particles.velocity")
            state.particles.velocities = toVec3s(field);
    }
}

void writeFrame(const std::filesystem::path& path, const Frame& frame) {
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("cannot write " + path.string());

    out.write(magic, sizeof magic);
    put(out, formatVersion);
    for (int a = 0; a < 3; ++a) put(out, static_cast<std::int32_t>(frame.resolution[a]));
    put(out, static_cast<double>(frame.cellSize));
    for (int a = 0; a < 3; ++a) put(out, static_cast<double>(frame.origin[a]));
    put(out, static_cast<double>(frame.time));
    put(out, static_cast<std::int64_t>(frame.step));
    put(out, static_cast<std::uint32_t>(frame.fields.size()));

    for (const FrameField& field : frame.fields) {
        put(out, static_cast<std::uint32_t>(field.name.size()));
        out.write(field.name.data(), static_cast<std::streamsize>(field.name.size()));
        put(out, static_cast<std::uint32_t>(field.location));
        put(out, field.components);
        put(out, static_cast<std::uint64_t>(field.values.size() / field.components));
        out.write(reinterpret_cast<const char*>(field.values.data()),
                  static_cast<std::streamsize>(field.values.size() * sizeof(float)));
    }

    if (!out) throw std::runtime_error("failed writing " + path.string());
}

Frame readFrame(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open " + path.string());

    char header[sizeof magic];
    in.read(header, sizeof header);
    if (!in || !std::equal(header, header + sizeof header, magic))
        throw std::runtime_error(path.string() + " is not a frame file");
    const auto version = get<std::uint32_t>(in, path);
    if (version != formatVersion)
        throw std::runtime_error(path.string() + " has unsupported version " +
                                 std::to_string(version));

    Frame frame;
    for (int a = 0; a < 3; ++a) frame.resolution[a] = get<std::int32_t>(in, path);
    frame.cellSize = get<double>(in, path);
    for (int a = 0; a < 3; ++a) frame.origin[a] = get<double>(in, path);
    frame.time = get<double>(in, path);
    frame.step = get<std::int64_t>(in, path);
    const auto fieldCount = get<std::uint32_t>(in, path);
    if (frame.resolution.minCoeff() <= 0 || frame.cellSize <= 0)
        throw std::runtime_error(path.string() + " has an invalid grid");
    const MacGrid grid(frame.resolution, frame.cellSize, frame.origin);

    for (std::uint32_t f = 0; f < fieldCount; ++f) {
        FrameField field;
        const auto nameLength = get<std::uint32_t>(in, path);
        if (nameLength > 256) throw std::runtime_error(path.string() + " has a corrupt field name");
        field.name.resize(nameLength);
        in.read(field.name.data(), nameLength);

        const auto location = get<std::uint32_t>(in, path);
        if (location > static_cast<std::uint32_t>(FieldLocation::Particle))
            throw std::runtime_error(path.string() + ": field " + field.name +
                                     " has an unknown location");
        field.location = static_cast<FieldLocation>(location);
        field.components = get<std::uint32_t>(in, path);
        const auto count = get<std::uint64_t>(in, path);

        const Index expected = expectedCount(grid, field.location);
        if (field.components == 0 ||
            (expected >= 0 && count != static_cast<std::uint64_t>(expected)))
            throw std::runtime_error(path.string() + ": field " + field.name +
                                     " does not match the grid");

        field.values.resize(count * field.components);
        in.read(reinterpret_cast<char*>(field.values.data()),
                static_cast<std::streamsize>(field.values.size() * sizeof(float)));
        if (!in) throw std::runtime_error("unexpected end of " + path.string());
        frame.fields.push_back(std::move(field));
    }

    return frame;
}

RecordingWriter::RecordingWriter(std::filesystem::path directory, Real framesPerSecond,
                                 const Simulation& simulation)
    : m_directory(std::move(directory)),
      m_framesPerSecond(framesPerSecond),
      m_startTime(simulation.time()) {
    if (framesPerSecond <= 0) throw std::invalid_argument("frames per second must be positive");

    std::filesystem::create_directories(m_directory / "frames");
    writeManifest(m_directory / "run.json", simulation, framesPerSecond);
    writeFrame(m_directory / "static.sfsf", captureStaticFields(simulation.state()));

    const std::vector<RigidBody>& bodies = simulation.state().rigidBodies;
    if (!bodies.empty()) {
        std::filesystem::create_directories(m_directory / "bodies");
        for (std::size_t body = 0; body < bodies.size(); ++body)
            writePly(m_directory / "bodies" / ("body_" + std::to_string(body) + ".ply"),
                     surfaceMesh(bodies[body]));
        std::ofstream(m_directory / "bodies" / "poses.txt");
    }
    record(simulation);
}

Real RecordingWriter::nextFrameTime() const {
    return m_startTime + static_cast<Real>(m_frameCount) / m_framesPerSecond;
}

void RecordingWriter::record(const Simulation& simulation) {
    writeFrame(framePath(m_directory, m_frameCount),
               captureDynamicFields(simulation.state(), simulation.time(),
                                    simulation.stepCount()));

    const std::vector<RigidBody>& bodies = simulation.state().rigidBodies;
    if (!bodies.empty()) {
        const std::filesystem::path path = m_directory / "bodies" / "poses.txt";
        std::ofstream poses(path, std::ios::app);
        if (!poses) throw std::runtime_error("cannot write " + path.string());
        poses.precision(9);
        for (std::size_t body = 0; body < bodies.size(); ++body) {
            const Vec3& center = bodies[body].centerOfMass;
            poses << (body == 0 ? "" : " ") << center[0] << ' ' << center[1] << ' ' << center[2];
            for (int row = 0; row < 3; ++row)
                for (int column = 0; column < 3; ++column)
                    poses << ' ' << bodies[body].rotation(row, column);
        }
        poses << '\n';
    }
    ++m_frameCount;
}

RecordingReader::RecordingReader(std::filesystem::path directory)
    : m_directory(std::move(directory)) {
    m_static = readFrame(m_directory / "static.sfsf");
    while (std::filesystem::exists(framePath(m_directory, m_frameCount))) ++m_frameCount;
    if (m_frameCount == 0) throw std::runtime_error("no frames in " + m_directory.string());

    if (m_frameCount >= 2) {
        const Real first = readFrame(framePath(m_directory, 0)).time;
        const Real second = readFrame(framePath(m_directory, 1)).time;
        if (second > first) m_framesPerSecond = 1 / (second - first);
    }
}

Real RecordingReader::load(Index frame, FluidState& state) const {
    if (frame < 0 || frame >= m_frameCount)
        throw std::out_of_range("frame " + std::to_string(frame) + " is not in the recording");

    applyFrame(m_static, state);
    const Frame dynamic = readFrame(framePath(m_directory, frame));
    state.psi.resize(0);
    applyFrame(dynamic, state);
    return dynamic.time;
}

std::filesystem::path recordingsRoot() {
    return std::filesystem::path("output") / "recordings";
}

std::filesystem::path newRecordingDirectory(const std::string& sceneName) {
    std::string name;
    for (const char c : sceneName)
        name += c == ' ' ? '-' : static_cast<char>(std::tolower(static_cast<unsigned char>(c)));

    const std::time_t now = std::time(nullptr);
    char stamp[32];
    std::strftime(stamp, sizeof stamp, "%Y%m%d-%H%M%S", std::localtime(&now));
    return recordingsRoot() / (name + "_" + stamp);
}

}
