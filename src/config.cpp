#include "config.h"

int SimulationConfig::getEquilibrationSteps(double beta, int dimension) {
    int base_steps = (dimension == 1) ? 2e4 : 2.5e5;
    // For higher beta values (lower temperatures), more steps are needed
    return (dimension == 2 && beta > 0.5) ? base_steps * 2 : base_steps;
}

std::string SimulationConfig::getOutputBasePath() {
    return "data/";
}

std::string SimulationConfig::getDimensionPath(int dimension) {
    return getOutputBasePath() + ((dimension == 1) ? "1D/" : "2D/");
}

std::vector<double> SimulationConfig::getTestBetaValues(int dimension) {
    if (dimension == 1) {
        return {0.1, 1.0, 2.0, 3.0};
    } else {
        return {0.1, 0.5, 1.0};
    }
}

int SimulationConfig::getMaxSamples(int dimension) {
    return (dimension == 1) ? 10000 : 1000;
}