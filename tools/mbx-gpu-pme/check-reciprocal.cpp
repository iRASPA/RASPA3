// Cross-check the installed MBX helPME path and the number of successful CUDA calls.
#include "potential/electrostatics/helpme.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using Matrix = helpme::Matrix<double>;
using Pme = helpme::PMEInstance<double>;

static void compare(const Matrix &cpu, const Matrix &gpu, double &largest) {
    for (size_t i = 0; i < cpu.nRows(); ++i) {
        for (size_t j = 0; j < cpu.nCols(); ++j) {
            const double error = std::abs(cpu[i][j] - gpu[i][j]);
            if (!std::isfinite(error) || error > 5e-11 * (1 + std::abs(cpu[i][j])))
                throw std::runtime_error("CPU/CUDA mismatch at probe " + std::to_string(i) +
                                         ", component " + std::to_string(j));
            largest = std::max(largest, error);
        }
    }
}

static void check(Pme &pme, const Matrix &xyz, const Matrix &parameters, int sourceDegree,
                  const Matrix &probes, int probeDegree, int components, bool withVirial, double &largest) {
    Matrix cpu(probes.nRows(), components);
    if (probes.nRows() != xyz.nRows()) cpu.setConstant(0.017);  // Accumulation at independent probe sites.
    Matrix gpu = cpu.clone();
    Matrix cpuVirial(1, 6);
    Matrix gpuVirial(1, 6);
    const auto before = mbx_gpu_pme_call_count();
    for (int enabled : {0, 1}) {
        mbx_gpu_pme_set_enabled(enabled);
        Matrix &result = enabled ? gpu : cpu;
        if (withVirial) {
            auto &virial = enabled ? gpuVirial : cpuVirial;
            pme.computePVRec(sourceDegree, parameters, xyz, probes, probeDegree, result, virial);
        } else {
            pme.computePRec(sourceDegree, parameters, xyz, probes, probeDegree, result);
        }
    }
    mbx_gpu_pme_set_enabled(0);
    if (mbx_gpu_pme_call_count() - before != (withVirial ? 0U : 1U))
        throw std::runtime_error("Unexpected number of CUDA reciprocal PME calls");
    compare(cpu, gpu, largest);
    if (withVirial) compare(cpuVirial, gpuVirial, largest);
}

// Exercise the installed helPME setup, including actual mesh dimensions and periodic translations.
static void checkMeshWarnings() {
    Matrix charges(2, 1);
    charges[0][0] = 0.7;
    charges[1][0] = -0.7;
    auto trial = [&](int power, const std::vector<int> &mesh, double lengthA,
                     double gamma, double translation, bool expectWarning) {
        Pme solver;
        solver.SetFFTDimension(mesh);
        solver.setup(power, 0.4, 4, 20, 20, 20, 1.0, 1);
        std::ostringstream log;
        auto *old = std::cerr.rdbuf(log.rdbuf());
        try {
            solver.setLatticeVectors(lengthA, 12, 12, 90, 90, gamma, Pme::LatticeType::XAligned);
        } catch (...) {
            std::cerr.rdbuf(old);
            throw;
        }
        std::cerr.rdbuf(old);
        const auto message = log.str();
        if (solver.GetFFTDimension() != mesh ||
            (message.find("[MBX PME] Warning:") != std::string::npos) != expectWarning)
            throw std::runtime_error("Unexpected PME grid or warning: " + message);
        if (expectWarning) {
            if (message.find("axis spacings") == std::string::npos ||
                message.find("|V|/(abc)=") == std::string::npos)
                throw std::runtime_error("Missing mesh geometry in warning");
            std::cerr << message;
        }
        const Matrix sites{{1.2 + translation, 2.3, 3.4}, {5.6 + translation, 1.2, 2.2}};
        return solver.computeERec(0, charges, sites);
    };
    const std::vector<int> cubic{20, 20, 20};
    const double cubicEnergy = trial(1, cubic, 12, 90, 0, false);
    if (std::abs(trial(1, cubic, 12, 90, 12, false) - cubicEnergy) > 1.e-11)
        throw std::runtime_error("Periodic translation changed the cubic-mesh energy");
    trial(1, cubic, 12, 60, 0, false);
    trial(1, cubic, 12, 120, 0, false);
    trial(1, cubic, 12, 20, 0, true);
    trial(1, cubic, 12, 20, 0, false);
    trial(1, cubic, 12, 90, 0, false);
    trial(1, cubic, 12, 20, 0, false);
    trial(1, {60, 20, 20}, 36, 90, 0, false);  // Long cell with proportional mesh.
    trial(1, {60, 20, 20}, 12, 90, 0, true);   // Fixed cubic cell, 3:1 spacing ratio.
    trial(6, {60, 20, 20}, 12, 90, 0, true);   // Independent dispersion warning.
}

int main(int argc, char **argv) {
    checkMeshWarnings();
    if (argc == 2 && std::string(argv[1]) == "--mesh-only") return 0;
    mbx_gpu_pme_require_device();
    if (mbx_gpu_pme_is_enabled()) throw std::runtime_error("CUDA must default to off");
    Matrix xyz{{0.0, 0.0, 0.0}, {1.8, 2.4, -2.1}, {13.6, -0.3, 6.1}, {4.3, 7.8, 9.2}};
    Matrix probe{{0.2, 1.7, 1.2}, {12.9, 1.5, 0.0}, {-0.2, 7.1, 5.1}};
    Matrix charges(4, 1);
    charges[0][0] = 0.63;
    charges[1][0] = -0.77;
    charges[2][0] = 0.33;
    charges[3][0] = -0.19;
    Matrix dipoles{{-0.1, 0.3, 0.7}, {0.01, 0.11, -0.4}, {0.2, -0.17, 0.4}, {0.09, -0.03, 0.02}};
    double largest = 0;
    for (int sizeA : {24, 25, 24}) {
        Pme pme;
        pme.setup(1, 0.4, 6, sizeA, 28, 30, 1.0, 1);
        for (const double gamma : {90.0, 104.0}) {
            // The second cell keeps the mesh shape but changes its reciprocal influence.
            pme.setLatticeVectors(12.0, 13.0, 15.0, 90.0, 90.0, gamma, Pme::LatticeType::XAligned);
            check(pme, xyz, charges, 0, xyz, 1, 4, false, largest);
            check(pme, xyz, dipoles, -1, xyz, -1, 3, false, largest);
            check(pme, xyz, dipoles, -1, probe, 2, 10, false, largest);
            check(pme, xyz, charges, 0, probe, -2, 6, false, largest);
            check(pme, xyz, charges, 0, xyz, 1, 4, true, largest);
        }
    }
    // Change the occupied sites without changing the cell or the FFT plan.
    Pme pme;
    pme.setup(1, 0.4, 6, 24, 28, 30, 1.0, 1);
    pme.setLatticeVectors(12.0, 13.0, 15.0, 90.0, 90.0, 104.0, Pme::LatticeType::XAligned);
    Matrix threeSites{{1.8, 2.4, -2.1}, {0, 0, 0}, {4.3, 7.8, 9.2}};
    Matrix threeCharges(3, 1);
    for (int i = 0; i < 3; ++i) threeCharges[i][0] = charges[i][0];
    check(pme, threeSites, threeCharges, 0, threeSites, 1, 4, false, largest);
    threeSites[1][2] += 0.001; // Move within one grid cell, keeping the spline starts.
    check(pme, threeSites, threeCharges, 0, threeSites, 1, 4, false, largest);
    check(pme, xyz, charges, 0, xyz, 1, 4, false, largest);
    Matrix first(4, 4), second(4, 4);
    mbx_gpu_pme_set_enabled(1);
    pme.computePRec(0, charges, xyz, xyz, 1, first);
    pme.computePRec(0, charges, xyz, xyz, 1, second);
    mbx_gpu_pme_set_enabled(0);
    if (!std::equal(first[0], first[0] + 16, second[0]))
        throw std::runtime_error("Repeated GPU potential/field differs on identical input");
    std::cout << "CUDA reciprocal calls = " << mbx_gpu_pme_call_count()
              << ", maximum absolute CPU/CUDA difference = " << largest << '\n';
}
