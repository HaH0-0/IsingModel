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


void analyzeBetaRange(int N, int max_steps, double beta_min, double beta_max, int num_points) {
    MonteCarloSimulator simulator(max_steps, N);
    
    // Create spacing of beta values
    std::vector<double> beta_values;
    double beta_step = (beta_max - beta_min) / (num_points - 1);
    for (int i = 0; i < num_points; i++) {
        beta_values.push_back(beta_min + i * beta_step);
    }
    
    // Create output file for summary
    std::ofstream summary_file("beta_analysis_summary.csv");
    summary_file << "Beta,EquilibriumSteps,SufficientConfigs,MeanEnergy,MeanMagnetization\n";
    
    // Analyze each beta value
    for (double beta : beta_values) {
        std::cout << "Analyzing beta = " << beta << std::endl;
        
        // Create model
        IsingModel model(N, beta);
        
        // Create convergence data file for this beta
        std::string filename = "confs/convergence_beta_" + std::to_string(beta) + ".csv";
        std::ofstream convergence_file(filename);
        
        // Find sufficient configs 
        int sufficient_configs = simulator.findConfigs(model, convergence_file);
        convergence_file.close();
        std::cout << "  Sufficient configs: " << sufficient_configs << std::endl;

        
        // Collect statistics
        double total_energy = 0.0;
        double total_mag = 0.0;
        int total_eq_steps = 0;
        
        for (int i = 0; i < sufficient_configs; i++) {
            model.initialize();

            // Equilibrate
            int equilibrium_steps = simulator.findMCSteps(model);
            for (int i = 0; i < equilibrium_steps; i++) {
                simulator.performSingleMCStep(model);
            }
            
            total_eq_steps += equilibrium_steps;
            total_energy += model.compute_energy();
            total_mag += model.compute_magnetization();
        }
        
        double mean_energy = total_energy / sufficient_configs;
        double mean_mag = total_mag / sufficient_configs;
        int mean_eq_steps = total_eq_steps / sufficient_configs;
        
        // Save to summary file
        summary_file << beta << "," << mean_eq_steps << "," 
                     << sufficient_configs << "," << mean_energy << "," 
                     << mean_mag << std::endl;
        
        std::cout << "  Analysis complete: Mean energy = " << mean_energy 
                  << ", Mean magnetization = " << mean_mag << std::endl;
    }
    
    summary_file.close();
    std::cout << "Beta range analysis complete. Results saved to beta_analysis_summary.csv" << std::endl;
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


    std::cout << "\nAnalyzing range of beta values...\n";
    analyzeBetaRange(N, max_steps, 0.1, 4, 100);

    
    return 0;
}
