#include "ising_model.h"
#include "monte_carlo_simulator.h"
#include "analysis.h"
#include <iostream>


int main() {
    int N = 100;       // Number of spins
    int max_steps = 10000;// Maximum Monte Carlo steps

    // List of beta values to test for empirical analysis
    std::vector<double> beta_values_eq = {0.3, 0.5, 1.5, 2.5, 3.5};

    for (double beta : beta_values_eq) {
        std::cout << "\nTesting for beta = " << beta << "\n";
        analyzeEquilibrium(N, max_steps, beta);
    }
    std::cout << "Equilibrium analysis complete.\n";

    // List of beta values to find appropriate number of samples
    std::vector<double> beta_values_config = {1, 1.5, 3, 3.5};

    // Run convergence analysis for specific beta values
    for (double beta : beta_values_config) {
        std::cout << "\nRunning convergence analysis for beta = " << beta << "\n";
        runConvergenceAnalysis(N, max_steps, beta);
    }
    std::cout << "\nConvergence analysis complete.\n";


    std::cout << "\nAnalyzing range of beta values...\n";
    analyzeBetaRange(N, max_steps, 0.1, 4, 50);

    
    return 0;
}