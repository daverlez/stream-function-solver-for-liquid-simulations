#pragma once

#include <filesystem>
#include <functional>

#include "core/common/types.hpp"

namespace sfs {

/*
 * Turns a recording (see RecordingWriter) into meshes a renderer can load, in simulation
 * coordinates (y up):
 *
 *  meshes.json                 frame count, frame rate, cell size, domain bounds and file names
 *  solid.ply                   the solids that never move, written once
 *  liquid/frame_00000.ply      the liquid surface of each frame
 *  particles/frame_00000.ply   the FLIP particles of each frame, coloured by the stream function
 *                              (see streamFunctionColors); only for recordings with particles
 *  bodies/body_0.ply           the rigid bodies, each in its own frame, and their poses in
 *  bodies/poses.txt            every frame, copied from the recording (see RecordingWriter)
 *
 * With smoothSurface, the liquid surface of a recording with particles is rebuilt from the
 * particles on a finer grid, as described in liquidSurfaceMesh, and blended with the frames
 * around it against flicker (see blendOverTime). The frames are read in order, each once, and
 * up to 2 surfaceBlendRadius + 1 of them are kept in memory.
 * meshes.json is written last, so a directory without it holds an interrupted export. onFrame, if
 * given, is called after each frame with the number of frames written so far and the total.
 * Throws std::runtime_error if the recording cannot be read or the meshes cannot be written.
 */
void exportMeshes(const std::filesystem::path& recordingDirectory,
                  const std::filesystem::path& outputDirectory, bool smoothSurface,
                  const std::function<void(Index written, Index total)>& onFrame = {});

}
