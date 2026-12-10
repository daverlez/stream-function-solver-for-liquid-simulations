#include <algorithm>
#include <atomic>
#include <chrono>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <iostream>
#include <map>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include "core/diagnostics.hpp"
#include "core/io/recording.hpp"
#include "core/scenes/scene.hpp"
#include "core/simulation.hpp"

namespace {

constexpr std::uintmax_t minimumFreeBytes = 5'000'000'000;
constexpr double framesPerSecond = 30;

std::atomic<bool> interrupted = false;

const std::map<std::string, sfs::SceneType> scenes = {
    {"dam-break", sfs::SceneType::DamBreak},     {"dam-break-holes", sfs::SceneType::DamBreakHoles},
    {"sphere-drop", sfs::SceneType::SphereDrop}, {"air-bubble", sfs::SceneType::AirBubble},
    {"hourglass", sfs::SceneType::Hourglass},    {"oblique-dam", sfs::SceneType::ObliqueDam},
    {"closed-tank", sfs::SceneType::ClosedTank}, {"paddle", sfs::SceneType::Paddle},
    {"box-drop", sfs::SceneType::BoxDrop},       {"couch", sfs::SceneType::Couch},
    {"bunny", sfs::SceneType::Bunny},
};
const std::map<std::string, sfs::TransportType> transports = {
    {"semi-lagrangian", sfs::TransportType::SemiLagrangian},
    {"flip", sfs::TransportType::Flip},
};
const std::map<std::string, sfs::ProjectorType> projectors = {
    {"pressure", sfs::ProjectorType::Pressure},
    {"stream-function", sfs::ProjectorType::StreamFunction},
};

template <typename Value>
std::string names(const std::map<std::string, Value>& choices) {
    std::string result;
    for (const auto& [name, value] : choices) result += (result.empty() ? "" : "|") + name;
    return result;
}

void printUsage() {
    const sfs::SimulationSettings defaults;
    std::cerr << "usage: sfs_run [options]\n"
              << "  --scene " << names(scenes) << "   (default dam-break)\n"
              << "  --resolution N      cells per unit length (default 32)\n"
              << "  --transport " << names(transports) << "   (default semi-lagrangian)\n"
              << "  --projector " << names(projectors) << "   (default pressure)\n"
              << "  --time SECONDS      stop once the simulation reaches this time (default 0:"
                 " never)\n"
              << "  --max-dt SECONDS    largest time step (default " << defaults.maxDt << ")\n"
              << "  --density D         density of the free bodies, relative to the liquid\n"
              << "                      (default: the scene's)\n"
              << "Records 30 frames per second into output/recordings/<scene>_<date>, like the\n"
              << "viewer. Ctrl-C finishes the current frame and stops.\n";
}

template <typename Value>
bool choose(const std::map<std::string, Value>& choices, const std::string& name, Value& value) {
    const auto found = choices.find(name);
    if (found == choices.end()) return false;
    value = found->second;
    return true;
}

std::string duration(double seconds) {
    const long total = static_cast<long>(seconds);
    char text[32];
    if (total >= 3600)
        std::snprintf(text, sizeof text, "%ldh%02ldm", total / 3600, total / 60 % 60);
    else
        std::snprintf(text, sizeof text, "%ldm%02lds", total / 60, total % 60);
    return text;
}

}

int main(int argc, char** argv) {
    sfs::SceneType sceneType = sfs::SceneType::DamBreak;
    int resolution = 32;
    double stopTime = 0;
    double density = 0;
    sfs::SimulationSettings settings;

    const std::vector<std::string> arguments(argv + 1, argv + argc);
    for (std::size_t i = 0; i < arguments.size(); ++i) {
        const std::string& option = arguments[i];
        if (option == "--help" || option == "-h") {
            printUsage();
            return 0;
        }
        if (i + 1 == arguments.size()) {
            std::cerr << "missing value after " << option << "\n";
            printUsage();
            return 1;
        }
        const std::string& value = arguments[++i];
        bool valid = true;
        try {
            if (option == "--scene")
                valid = choose(scenes, value, sceneType);
            else if (option == "--transport")
                valid = choose(transports, value, settings.transport);
            else if (option == "--projector")
                valid = choose(projectors, value, settings.projector);
            else if (option == "--resolution")
                valid = (resolution = std::stoi(value)) > 0;
            else if (option == "--time")
                valid = (stopTime = std::stod(value)) >= 0;
            else if (option == "--density")
                valid = (density = std::stod(value)) > 0;
            else if (option == "--max-dt")
                valid = (settings.maxDt = std::stod(value)) > 0;
            else
                valid = false;
        } catch (const std::exception&) {
            valid = false;
        }
        if (!valid) {
            std::cerr << "invalid option: " << option << " " << value << "\n";
            printUsage();
            return 1;
        }
    }

    std::signal(SIGINT, [](int) { interrupted = true; });

    try {
        sfs::Scene scene = sfs::makeScene(sceneType, resolution);
        if (density > 0)
            for (sfs::RigidBody& body : scene.bodies)
                if (!body.scripted) body.density = density;
        sfs::Simulation simulation(settings, std::move(scene));
        const sfs::Vec3i& grid = simulation.state().grid.resolution();
        sfs::RecordingWriter recording(sfs::newRecordingDirectory(simulation.scene().name),
                                       framesPerSecond, simulation);
        const double initialVolume = sfs::liquidVolume(simulation.state());

        std::cout << simulation.scene().name << ", " << grid[0] << " x " << grid[1] << " x "
                  << grid[2] << " cells, " << simulation.state().particles.size()
                  << " particles, max dt " << settings.maxDt << " s, "
                  << (stopTime > 0 ? "until t = " + std::to_string(stopTime) + " s"
                                   : std::string("until Ctrl-C"))
                  << "\nrecording into " << recording.directory().string() << std::endl;

        const auto start = std::chrono::steady_clock::now();
        sfs::Index previousSteps = 0;
        std::string reason = "interrupted";
        while (!interrupted) {
            if (stopTime > 0 && simulation.time() >= stopTime - 1e-9) {
                reason = "stop time reached";
                break;
            }
            simulation.advanceTo(recording.nextFrameTime());
            recording.record(simulation);

            const double elapsed =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            const double perFrame = elapsed / (recording.frameCount() - 1);
            std::error_code error;
            const std::uintmax_t freeBytes =
                std::filesystem::space(recording.directory(), error).available;
            const sfs::ProjectionStats& stats = simulation.lastProjectionStats();
            char line[256];
            std::snprintf(line, sizeof line,
                          "frame %4lld  t %7.3f s  %3lld steps  dt %.5f  %4lld iterations  "
                          "volume %+6.2f%%  %s/frame",
                          static_cast<long long>(recording.frameCount() - 1), simulation.time(),
                          static_cast<long long>(simulation.stepCount() - previousSteps),
                          simulation.lastDt(), static_cast<long long>(stats.iterations),
                          100 * (sfs::liquidVolume(simulation.state()) / initialVolume - 1),
                          duration(perFrame).c_str());
            std::cout << line;
            if (stopTime > 0)
                std::cout << "  left "
                          << duration(perFrame * framesPerSecond *
                                      std::max(stopTime - simulation.time(), 0.0));
            if (!error) std::cout << "  disk " << freeBytes / 1'000'000'000 << " GB free";
            std::cout << std::endl;
            previousSteps = simulation.stepCount();

            if (!simulation.isFinite()) {
                reason = "the velocity is no longer finite";
                break;
            }
            if (!error && freeBytes < minimumFreeBytes) {
                reason = "less than 5 GB left on the disk";
                break;
            }
        }

        std::cout << "stopped (" << reason << ") at t = " << simulation.time() << " s after "
                  << recording.frameCount() << " frames: " << recording.directory().string()
                  << std::endl;
    } catch (const std::exception& error) {
        std::cerr << "sfs_run: " << error.what() << "\n";
        return 1;
    }
    return 0;
}
