#include "ising_model.h"
#include "monte_carlo_simulator.h"
#include "analysis.h"
#include "config.h"
#include "utils.h"
#include <iostream>
#include <string>
#include <vector>
#include <memory>


// Function to run 1D simulations
void run1DSimulations() {
    std::cout << "Starting 1D Ising Model simulations\n";
    
    int N = 100;  // Number of spins
    int max_steps = 1e5;  // Maximum Monte Carlo steps
    
    // Create output directories
    IsingUtils::createDirectory(SimulationConfig::getDimensionPath(1) + "equilibrium");
    IsingUtils::createDirectory(SimulationConfig::getDimensionPath(1) + "convergence");
    IsingUtils::createDirectory(SimulationConfig::getDimensionPath(1) + "summary");
    
    
    // List of beta values to test
    auto beta_values = SimulationConfig::getTestBetaValues(1);
    
    // Analyze equilibrium for each beta
    for (double beta : beta_values) {
        std::cout << "Analyzing equilibrium for beta = " + IsingUtils::formatDouble(beta, 2) << "\n";
        Analysis::analyzeEquilibrium(N, max_steps, beta, 1);
    }
    
    // Run convergence analysis
    for (double beta : beta_values) {
        std::cout << "Running convergence analysis for beta = " + IsingUtils::formatDouble(beta, 2) << "\n";
        Analysis::runConvergenceAnalysis(N, max_steps, beta, 1);
    }

    Analysis::testThreeAtomModel(2e4);
    
    
    // Analyze full beta range
    std::cout << "Analyzing beta range from 0.1 to 4.0\n";
    auto results = Analysis::analyzeBetaRange(N, max_steps, 0.1, 4, 50, 1);
    
    std::cout << "1D simulations complete\n";
}

// Function to run 2D simulations
void run2DSimulations() {
    std::cout << "Starting 2D Ising Model simulations\n";
    
    int grid_size = 100;  // One side length for 2D grid (total N = grid_size²)
    int N = grid_size * grid_size;
    int max_steps = 1e6;  // More steps needed for 2D
    
    // Create output directories
    IsingUtils::createDirectory(SimulationConfig::getDimensionPath(2) + "equilibrium");
    IsingUtils::createDirectory(SimulationConfig::getDimensionPath(2) + "convergence");
    IsingUtils::createDirectory(SimulationConfig::getDimensionPath(2) + "summary");
    IsingUtils::createDirectory(SimulationConfig::getDimensionPath(2) + "evolution");
    
    // List of beta values to test
    auto beta_values = SimulationConfig::getTestBetaValues(2);
    
    // Special focus on values around the critical point for 2D
    for (double beta : beta_values) {
        std::cout << "Analyzing equilibrium for beta = " + IsingUtils::formatDouble(beta, 2) << "\n";
        Analysis::analyzeEquilibrium(N, max_steps, beta, 2);
    }
    
        
    // Run convergence analysis
    for (double beta : beta_values) {
        std::cout << "Running convergence analysis for beta = " + IsingUtils::formatDouble(beta, 2) << "\n";
        Analysis::runConvergenceAnalysis(N, max_steps, beta, 2);
    }

    // Capture evolution of the system for visualization
    for (double beta : beta_values){
        IsingModel model(N, beta, 2);  
        std::cout << "Capturing evolution at critical temperature (beta =  " << beta << ")\n";
        Analysis::captureEvolution(model, 2e5, beta, 100);
    }


        
    // Analyze full beta range
    std::cout << "Analyzing beta range from 0.1 to 1.0\n";
    auto results = Analysis::analyzeBetaRange(N, max_steps, 0.1, 1.0, 20, 2);
    
    std::cout << "2D simulations complete\n";
}

int main() {

    run1DSimulations();
    run2DSimulations();

    
    return 0;
}