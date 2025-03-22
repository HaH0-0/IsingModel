#include "ising_model.h"
#include "monte_carlo_simulator.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>  // For std::setprecision

int main() {
    int N = 100;       // Number of spins
    int max_steps = 10000;// Maximum Monte Carlo steps

    // List of beta values to test for empirical analysis
    std::vector<double> beta_values = {0.1, 0.5, 1.0, 2.0};

    MonteCarloSimulator simulator(max_steps, N);

    for (double beta : beta_values) {
        std::cout << "Testing for beta = " << beta << "\n";
        
        // Initialize Ising model for the current beta
        IsingModel model(N, beta);
        
        // Estimate the "sufficient" steps for the current model
        int MCSteps = simulator.findMCSteps(model);
        std::cout << "Equilibrium detected at step: " << MCSteps << "\n";

        // Formate filename with 1 decimal precision
        std::ostringstream ss;
        ss << std::fixed << std::setprecision(1) << beta;
        std::string filename = "energy_vs_steps_beta_" + ss.str() + ".csv";
        
        // Open output file and run full simulation
        std::ofstream file(filename);
        simulator.runSimulation(model, file, MCSteps);
        file.close();

        std::cout << "Data saved to: " << filename << "\n\n";
    }

    std::cout << "Equilibration analysis complete.\n";

    return 0;
}
