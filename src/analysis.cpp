#include "analysis.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <filesystem>
#include <cmath>
#include <vector>


bool createOutput(const std::string& path) {
    try {
        if (!std::filesystem::exists(path)) {
            return std::filesystem::create_directories(path);
        }
        return true;
    } catch (const std::exception& e) {
        std::cerr << "Error creating directory: " << e.what() << std::endl;
        return false;
    }
}

void analyzeEquilibrium(int N, int max_steps, double beta) {
    // Create output directory
    std::string output_dir = "data/equilibrium";
    createOutput(output_dir);

    // Initialize model and simulator
    IsingModel model(N, beta);
    MonteCarloSimulator simulator(max_steps, N);

    // Find equilibrium MC steps
    int MCSteps = simulator.findMCSteps(model);
    std::cout << "For beta = " << beta << ": Equilibrium detected at step: " << MCSteps << "\n";

    // Format filename with 1 decimal precision
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(1) << beta;
    std::string filename = output_dir + "/energy_vs_steps_beta_" + ss.str() + ".csv";
    
    // Open output file and run full simulation
    std::ofstream file(filename);
    simulator.runSimulation(model, file, MCSteps);
    file.close();

    std::cout << "Data saved to: " << filename << "\n";
}


void runConvergenceAnalysis(int N, int max_steps, double beta) {
    // Create output directory
    std::string output_dir = "data/convergence";
    createOutput(output_dir);

    IsingModel model(N, beta);  // Create  model
    MonteCarloSimulator simulator(max_steps, model.size);  // Create simulator
    
    // Create file for convergence data
    std::string filename = output_dir + "/convergence_beta_" + std::to_string(beta)  + ".csv";
    std::ofstream convergenceFile(filename);
    
    // Find sufficient samples and save convergence data
    int sufficient_samples = simulator.findConfigs(model, convergenceFile);
    
    convergenceFile.close();
    
    std::cout << "For beta = " << beta << ":\n";
    std::cout << "  Sufficient samples: " << sufficient_samples << "\n";
}


void analyzeBetaRange(int N, int max_steps, double beta_min, double beta_max, int num_points) {
    // Create output directory
    std::string summary_dir = "data/summary";
    createOutput(summary_dir);
    
    MonteCarloSimulator simulator(max_steps, N);
    
    // Create spacing of beta values
    std::vector<double> beta_values;
    double beta_step = (beta_max - beta_min) / (num_points - 1);
    for (int i = 0; i < num_points; i++) {
        beta_values.push_back(beta_min + i * beta_step);
    }
    
    // Create output file for summary
    std::string summary_filename = summary_dir + "/beta_analysis_summary.csv";
    std::ofstream summary_file(summary_filename);
    summary_file << "Beta,EquilibriumSteps,SufficientConfigs,MeanEnergy,MeanMagnetization\n";
    
    // Analyze each beta value
    for (double beta : beta_values) {
        std::cout << "Analyzing beta = " << beta << std::endl;
        
        // Create model
        IsingModel model(N, beta);
        
        // Create convergence data file for this beta
        std::string filename = summary_dir + "/convergence_beta_" + std::to_string(beta) + ".csv";
        std::ofstream convergence_file(filename);   
        
        // Find sufficient configs 
        int sufficient_configs = simulator.findConfigs(model, convergence_file);
        convergence_file.close();

        // Read back the convergence data to get the statistics
        std::ifstream read_file(filename);
        std::string line;
        std::string header;
        
        // Skip header
        std::getline(read_file, header);
        
        // Read the last line to get the final statistics
        std::string last_line;
        while (std::getline(read_file, line)) {
            if (!line.empty()) {
                last_line = line;
            }
        }
        read_file.close();
        
        // Parse the last line to extract statistics
        double mean_energy = 0.0;
        double mean_mag = 0.0;
        int mean_eq_steps = 0;
        int total_samples = 0;
        
        if (!last_line.empty()) {
            // Format: Samples,MeanEnergy,EnergyError,MeanMagnetization,MagnetizationError,MeanEquilibriumSteps
            std::stringstream ss(last_line);
            std::string field;
            
            // Get samples
            std::getline(ss, field, ',');
            total_samples = std::stoi(field);
            
            // Get mean energy
            std::getline(ss, field, ',');
            mean_energy = std::stod(field);
            
            // Skip energy error
            std::getline(ss, field, ',');
            
            // Get mean magnetization
            std::getline(ss, field, ',');
            mean_mag = std::stod(field);
            
            // Skip magnetization error
            std::getline(ss, field, ',');
            
            // Get mean equilibrium steps
            std::getline(ss, field, ',');
            mean_eq_steps = std::stoi(field);
        }
        
        std::cout << "  Sufficient configs: " << sufficient_configs << std::endl;
        std::cout << "  Mean equilibrium steps: " << mean_eq_steps << std::endl;
        
        // Save to summary file
        summary_file << beta << "," << mean_eq_steps << "," 
                     << sufficient_configs << "," << mean_energy << "," 
                     << mean_mag << std::endl;
        
        std::cout << "  Analysis complete: Mean energy = " << mean_energy 
                  << ", Mean magnetization = " << mean_mag << std::endl;
    }
    
    summary_file.close();
    std::cout << "Beta range analysis complete. Results saved to " << summary_filename << std::endl;
}