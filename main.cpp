#include "ising_model.h"
#include "monte_carlo_simulator.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>  // For std::setprecision


void analyzeEquilibrium(int N, int max_steps, double beta) {
    IsingModel model(N, beta);
    MonteCarloSimulator simulator(max_steps, N);

    int MCSteps = simulator.findMCSteps(model);
    std::cout << "For beta = " << beta << ": Equilibrium detected at step: " << MCSteps << "\n";

    // Format filename with 1 decimal precision
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(1) << beta;
    std::string filename = "energy_vs_steps_beta_" + ss.str() + ".csv";
    
    // Open output file and run full simulation
    std::ofstream file(filename);
    simulator.runSimulation(model, file, MCSteps);
    file.close();

    std::cout << "Data saved to: " << filename << "\n";
}

void runConvergenceAnalysis(int N, int max_steps, double beta) {
    IsingModel model(N, beta);  // Create your model
    MonteCarloSimulator simulator(max_steps, model.size);  // Create simulator
    
    // Find equilibrium steps first
    int equilibriumSteps = simulator.findMCSteps(model);
    
    // Create file for convergence data
    std::string filename = "convergence_beta_" + std::to_string(beta)  + ".csv";
    std::ofstream convergenceFile(filename);
    
    // Find sufficient samples and save convergence data
    int sufficient_samples = simulator.findConfigs(model, convergenceFile);
    
    convergenceFile.close();
    
    std::cout << "For beta = " << beta << ":\n";
    std::cout << "  Equilibrium reached after " << equilibriumSteps << " steps\n";
    std::cout << "  Sufficient samples: " << sufficient_samples << "\n";
}

int main() {
    int N = 100;       // Number of spins
    int max_steps = 10000;// Maximum Monte Carlo steps

    // List of beta values to test for empirical analysis
    std::vector<double> beta_values_eq = {0.1, 0.5, 1.0, 2.0};


    for (double beta : beta_values_eq) {
        std::cout << "\nTesting for beta = " << beta << "\n";
        analyzeEquilibrium(N, max_steps, beta);
    }
    std::cout << "Equilibrium analysis complete.\n";

    // List of beta values to find appropriate number of samples
    std::vector<double> beta_values_config = {1, 1.5, 2, 3};

    // Run convergence analysis for specific beta values
    for (double beta : beta_values_config) {
        std::cout << "\nRunning convergence analysis for beta = " << beta << "\n";
        runConvergenceAnalysis(N, max_steps, beta);
    }
    std::cout << "\nConvergence analysis complete.\n";

    
    return 0;
}
