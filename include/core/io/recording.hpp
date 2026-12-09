#pragma once

#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

#include "core/common/types.hpp"
#include "core/fluid_state.hpp"

namespace sfs {

class Simulation;

/*
 * Where the values of a frame field live: one value (or one vector) per cell, node, face, edge or
 * particle of the frame's grid. The number of values is checked against the grid when reading.
 */
enum class FieldLocation : std::uint32_t { Cell, Node, Face, Edge, Particle };

struct FrameField {
    std::string name;
    FieldLocation location = FieldLocation::Cell;
    std::uint32_t components = 1;
    std::vector<float> values;
};

/*
 * A snapshot of named arrays on a grid at one point in time: the unit of a recording.
 *
 * The header places the grid in world space (resolution, cell size, origin), so a reader such as a
 * renderer needs nothing else to position the data. The fields are a list of named arrays stored
 * as 32-bit floats; new fields (e.g. stream function values, per-particle colours) can be added
 * without breaking existing readers, which ignore names they do not know.
 *
 * Fields written by the simulation:
 *  - liquidPhi             cell       1 component
 *  - u                     face       1 component
 *  - psi                   edge       1 component   (only when the projector computes one)
 *  - particles.position    particle   3 components
 *  - particles.velocity    particle   3 components
 *  - solidPhi              node       1 component   (static, written once per recording)
 *  - openFaceFractions     face       1 component   (static, written once per recording)
 *
 * With rigid bodies, the static frame holds the solids that never move, and every frame holds
 * solidPhi and openFaceFractions with the bodies where they are at that time.
 *
 * File layout (native little-endian): "SFSF", uint32 version, int32 resolution[3], float64 cell
 * size, float64 origin[3], float64 time, int64 step, uint32 field count, then for each field:
 * uint32 name length, name bytes, uint32 location, uint32 components, uint64 count, and
 * count * components float32 values.
 */
struct Frame {
    Vec3i resolution = Vec3i::Zero();
    Real cellSize = 0;
    Vec3 origin = Vec3::Zero();
    Real time = 0;
    Index step = 0;
    std::vector<FrameField> fields;

    [[nodiscard]] const FrameField* find(const std::string& name) const;
};

[[nodiscard]] Frame captureDynamicFields(const FluidState& state, Real time, Index step);
[[nodiscard]] Frame captureStaticFields(const FluidState& state);

/*
 * Copies the known fields of a frame into a state, reallocating the state if its grid differs from
 * the frame's. Unknown fields are ignored.
 */
void applyFrame(const Frame& frame, FluidState& state);

/*
 * Write and read a frame file. Reading throws std::runtime_error for anything that is not a valid
 * frame: wrong magic or version, truncated data, or a field whose size does not match the grid.
 */
void writeFrame(const std::filesystem::path& path, const Frame& frame);
[[nodiscard]] Frame readFrame(const std::filesystem::path& path);

/*
 * A recording is a directory:
 *
 *  run.json                    human-readable description: scene, methods, frame rate, grid
 *  static.sfsf                 the fields that never change
 *  frames/frame_00000.sfsf     one file per frame, frame k at start time + k / framesPerSecond
 *  bodies/body_0.ply           with rigid bodies: the surface of each body in its own frame
 *                              (see surfaceMesh), written once
 *  bodies/poses.txt            one line per frame: for each body, its center of mass (3 numbers)
 *                              and its rotation matrix (9 numbers, row by row), separated by
 *                              spaces; world = rotation * body + center
 *
 * The writer records frame 0 from the simulation's current state when it is created; afterwards,
 * advance the simulation to nextFrameTime() and call record() for each new frame.
 */
class RecordingWriter {
public:
    RecordingWriter(std::filesystem::path directory, Real framesPerSecond,
                    const Simulation& simulation);

    [[nodiscard]] Real nextFrameTime() const;
    void record(const Simulation& simulation);

    [[nodiscard]] Index frameCount() const { return m_frameCount; }
    [[nodiscard]] const std::filesystem::path& directory() const { return m_directory; }

private:
    std::filesystem::path m_directory;
    Real m_framesPerSecond;
    Real m_startTime;
    Index m_frameCount = 0;
};

/*
 * Where recordings go, relative to the working directory: output/recordings.
 */
[[nodiscard]] std::filesystem::path recordingsRoot();

/*
 * The directory for a new recording of the scene: recordingsRoot()/<name>_<YYYYMMDD-HHMMSS>, where
 * <name> is the scene name in lower case with dashes for spaces, and the stamp is the local time.
 */
[[nodiscard]] std::filesystem::path newRecordingDirectory(const std::string& sceneName);

/*
 * Reads a recording written by RecordingWriter. The frame rate is taken from the times of the
 * first two frames (0 if there is only one frame). load() fills a state with the static fields and
 * the given frame, and returns the frame's time. psi is cleared first, so a frame without it (the
 * first one, or any frame of a pressure run) does not keep the one of a previously loaded frame.
 */
class RecordingReader {
public:
    explicit RecordingReader(std::filesystem::path directory);

    [[nodiscard]] Index frameCount() const { return m_frameCount; }
    [[nodiscard]] Real framesPerSecond() const { return m_framesPerSecond; }
    Real load(Index frame, FluidState& state) const;

private:
    std::filesystem::path m_directory;
    Frame m_static;
    Index m_frameCount = 0;
    Real m_framesPerSecond = 0;
};

}
