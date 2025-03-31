#ifndef CONFIG_H
#define CONFIG_H

#include <string>
#include <vector>

/**
 * Centralized configuration class for Ising model simulations
 * This provides a single point of control for all simulation parameters
 */
class SimulationConfig {
public:
    // Constants
    static constexpr double DEFAULT_J = 1.0;  // Default interaction energy
    static constexpr int DEFAULT_SEED = 12345;  // Default random seed
    static constexpr double DEFAULT_EPSILON = 0.001;  // Default convergence threshold
    
    // Functions to get configuration values
    static int getEquilibrationSteps(double beta, int dimension);
    static std::string getOutputBasePath();
    static std::string getDimensionPath(int dimension);
    static std::vector<double> getTestBetaValues(int dimension);
    static int getMaxSamples(int dimension);
};

#endif 