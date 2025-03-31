#include "analysis.h"
#include "utils.h"
#include "config.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <filesystem>
#include <cmath>
#include <vector>
#include <numeric>

namespace Analysis {

void analyzeEquilibrium(int N, int max_steps, double beta, int dimension) {
    // Create output directory
    std::string dim_str = (dimension == 1) ? "1D" : "2D";
    std::string output_dir = SimulationConfig::getDimensionPath(dimension) + "equilibrium";
    IsingUtils::createDirectory(output_dir);

    // Initialize model and simulator
    std::cout << "Analyzing equilibrium for " + dim_str + " model with beta = " + IsingUtils::formatDouble(beta, 2) << "\n";
    IsingModel model(N, beta, dimension);
    MonteCarloSimulator simulator(max_steps, model.getSize());

    // Format filename with 1 decimal precision
    std::string filename = output_dir + "/" + dim_str + "_energy_vs_steps_beta_" + 
                         IsingUtils::formatDouble(beta, 1) + ".csv";
    
    // Open output file and run full simulation
    std::ofstream file(filename);

    
    simulator.runSimulation(model, file);
    file.close();

    std::cout << "Equilibrium data saved to: " + filename << "\n";
}

void runConvergenceAnalysis(int N, int max_steps, double beta, int dimension, double eps) {
    // Create output directory
    std::string dim_str = (dimension == 1) ? "1D" : "2D";
    std::string output_dir = SimulationConfig::getDimensionPath(dimension) + "convergence";
    IsingUtils::createDirectory(output_dir);

    // Initialize model and simulator
    std::cout <<"Running convergence analysis for " + dim_str + " model with beta = " + 
                IsingUtils::formatDouble(beta, 2) << "\n";
    
    IsingModel model(N, beta, dimension);
    MonteCarloSimulator simulator(max_steps, model.getSize());
    
    // Determine equilibration steps based on dimension and beta
    int eq_steps = SimulationConfig::getEquilibrationSteps(beta, dimension);
    
    // Create file for convergence data
    std::string filename = output_dir + "/" + dim_str + "_convergence_beta_" + 
                         IsingUtils::formatDouble(beta, 2) + ".csv";
    std::ofstream convergenceFile(filename);
    
    // Find sufficient samples and save convergence data
    int sufficient_samples = simulator.findConfigs(model, convergenceFile, eq_steps, eps);
    
    convergenceFile.close();
    
    std::cout << "Convergence analysis for beta = " + IsingUtils::formatDouble(beta, 2) + ":\n";
    std::cout << "  Equilibration steps used: " + std::to_string(eq_steps) << "\n";
    std::cout << "  Sufficient samples: " + std::to_string(sufficient_samples) << "\n";
    std::cout << "  Data saved to: " + filename << "\n";
}

std::vector<BetaAnalysisResult> analyzeBetaRange(
    int N, int max_steps, double beta_min, double beta_max, int num_points, int dimension) {
    
    // Create output directory
    std::string dim_str = (dimension == 1) ? "1D" : "2D";
    std::string summary_dir = SimulationConfig::getDimensionPath(dimension) + "summary";
    IsingUtils::createDirectory(summary_dir);
    
    // Create vector to store results
    std::vector<BetaAnalysisResult> results;
    
    // Create spacing of beta values
    std::vector<double> beta_values;
    double beta_step = (beta_max - beta_min) / (num_points - 1);
    for (int i = 0; i < num_points; i++) {
        beta_values.push_back(beta_min + i * beta_step);
    }
    
    // Create output file for summary
    std::string summary_filename = summary_dir + "/" + dim_str + "_beta_analysis_summary.csv";
    std::ofstream summary_file(summary_filename);
    

    
    summary_file << "Beta,EquilibriumSteps,SufficientConfigs,MeanEnergy,MeanAbsMagnetization\n";
    
    std::cout << "Analyzing " + std::to_string(num_points) + " beta values from " + 
                IsingUtils::formatDouble(beta_min, 2) + " to " + 
                IsingUtils::formatDouble(beta_max, 2) + " for " + dim_str + " model\n";
    
    // Analyze each beta value
    for (double beta : beta_values) {
        std::cout << "Analyzing beta = " + IsingUtils::formatDouble(beta, 3) << "\n";
        
        // Create model
        IsingModel model(N, beta, dimension);
        MonteCarloSimulator simulator(max_steps, model.getSize());
        
        // Determine equilibration steps
        int eq_steps = SimulationConfig::getEquilibrationSteps(beta, dimension);
        
        // Create convergence data file for this beta
        std::string filename = summary_dir + "/" + dim_str + "_convergence_beta_" + 
                             IsingUtils::formatDouble(beta, 3) + ".csv";
        std::ofstream convergence_file(filename);
        

        // Find sufficient configs
        int sufficient_configs = simulator.findConfigs(model, convergence_file, eq_steps);
        convergence_file.close();
        
        // Now read the last line from the convergence file to get the final statistics
        std::ifstream read_file(filename);
        std::string line, header;
        
        // Skip header
        std::getline(read_file, header);
        
        // Read to the last line (contains converged values)
        std::string last_line;
        while (std::getline(read_file, line)) {
            if (!line.empty()) {
                last_line = line;
            }
        }
        read_file.close();
        
        // Parse the last line to extract final statistics
        double mean_energy = 0.0;
        double mean_mag = 0.0;
        double energy_error = 0.0;
        double mag_error = 0.0;
        
        if (!last_line.empty()) {
            // Format: Samples,MeanEnergy,EnergyError,MeanMagnetization,MagnetizationError
            std::stringstream ss(last_line);
            std::string field;
            
            // Skip samples field
            std::getline(ss, field, ',');
            
            // Get mean energy
            std::getline(ss, field, ',');
            mean_energy = std::stod(field);
            
            // Get energy error
            std::getline(ss, field, ',');
            energy_error = std::stod(field);
            
            // Get mean magnetization
            std::getline(ss, field, ',');
            mean_mag = std::stod(field);
            
            // Get magnetization error
            std::getline(ss, field, ',');
            mag_error = std::stod(field);
        }
        
        // Store results
        BetaAnalysisResult result;
        result.beta = beta;
        result.equilibrium_steps = eq_steps;
        result.sufficient_configs = sufficient_configs;
        result.mean_energy = mean_energy;
        result.mean_magnetization = mean_mag;

        results.push_back(result);
        
        // Save to summary file
        summary_file << beta << "," << eq_steps << "," 
                     << sufficient_configs << "," << mean_energy << "," 
                     << mean_mag << std::endl;
        
        std::cout << "  Analysis complete: Energy = " + 
                    IsingUtils::formatDouble(mean_energy, 6) + " ± " + 
                    IsingUtils::formatDouble(energy_error, 6) + 
                    ", |M| = " + 
                    IsingUtils::formatDouble(mean_mag, 6) + " ± " + 
                    IsingUtils::formatDouble(mag_error, 6) << "\n";
    }
    
    summary_file.close();
    std::cout << "Beta range analysis complete. Results saved to " + summary_filename << std::endl;
    
    return results;
}

void testThreeAtomModel(int eq_steps) {
    std::cout << "===== Testing 3-Atom Ising Model =====\n";
    
    // Create a small model with just 3 atoms
    const int N = 3;
    
    // Test at different beta values
    std::vector<double> test_betas = {0.1, 0.5, 1.0, 2.0, 5.0};
    
    // Table header for results
    std::cout << std::setw(10) << "Beta" 
              << std::setw(15) << "Avg Energy" 
              << std::setw(15) << "Expected"
              << std::setw(15) << "Avg |Mag|"
              << std::setw(15) << "Expected" << std::endl;
    
    for (double beta : test_betas) {
        // Create the model with specified beta
        IsingModel model(N, beta);
        
        // Exact calculation for 3-atom chain
        // Calculate the partition function Z and expected values
        double J = 1.0;  // Assuming J=1
        
        // Energy levels and degeneracies for 3-atom chain:
        // E = -2J: 2 states (all up or all down) - |M| = 3/3 = 1
        // E = 0J:  4 states (one flip or two adjacent flips) - |M| = 1/3
        // E = 2J:  2 states (middle spin opposite of ends) - |M| = 1/3
        
        double Z = 2 * exp(2 * beta * J) + 4 * exp(0) + 2 * exp(-2 * beta * J);
        
        // Expected energy = Σ(E_i * exp(-beta*E_i)) / Z
        double expected_energy = (-2*J * 2 * exp(2*beta*J) + 0 * 4 * exp(0) + 2*J * 2 * exp(-2*beta*J)) / Z;
        
        // For absolute magnetization, we calculate the Boltzmann-weighted average of |M|/N
        // States with E = -2J have |M|/N = 1 (2 states)
        // States with E = 0J have |M|/N = 1/3 (4 states)
        // States with E = 2J have |M|/N = 1/3 (2 states)
        double expected_abs_mag = (1.0 * 2 * exp(2*beta*J) + (1.0/3.0) * 4 * exp(0) + (1.0/3.0) * 2 * exp(-2*beta*J)) / Z;
        
        // Test all 8 possible configurations
        std::vector<std::vector<int>> all_configs = {
            {1, 1, 1},    // All up
            {1, 1, -1},   // First two up, last down
            {1, -1, 1},   // First and last up, middle down
            {1, -1, -1},  // First up, last two down
            {-1, 1, 1},   // First down, last two up
            {-1, 1, -1},  // First and last down, middle up
            {-1, -1, 1},  // First two down, last up
            {-1, -1, -1}  // All down
        };
        
        // For each configuration, calculate weight, energy, and magnetization
        double weighted_energy_sum = 0.0;
        double weighted_abs_mag_sum = 0.0;
        double total_weight = 0.0;
        
        for (const auto& config : all_configs) {
            // Set model to this specific configuration
            model.resetSpins();
            for (int i = 0; i < N; i++) {
                model.setSpinAt(i, config[i]);
            }
            
            // Calculate energy for this configuration
            double energy = model.compute_energy();
            double mag = model.compute_magnetization();
            double abs_mag = std::abs(mag) / N;  // Normalize by N for per-spin magnetization
            
            // Calculate Boltzmann weight
            double weight = exp(-beta * energy);
            total_weight += weight;
            
            // Add weighted contributions
            weighted_energy_sum += energy * weight;
            weighted_abs_mag_sum += abs_mag * weight;
            
            // Log each configuration for debugging
            std::cout << "Config: " + 
                         std::string(config[0] == 1 ? "↑" : "↓") + " " +
                         std::string(config[1] == 1 ? "↑" : "↓") + " " +
                         std::string(config[2] == 1 ? "↑" : "↓") + 
                         " | E = " + IsingUtils::formatDouble(energy) + 
                         ", M = " + IsingUtils::formatDouble(mag) + 
                         ", |M|/N = " + IsingUtils::formatDouble(abs_mag) + 
                         ", weight = " + IsingUtils::formatDouble(weight) << "\n";
        }
        
        // Calculate weighted averages
        double avg_energy = weighted_energy_sum / total_weight;
        double avg_abs_mag = weighted_abs_mag_sum / total_weight;
        
        // Print results in a nicely formatted table
        std::cout << std::fixed << std::setprecision(6)
                  << std::setw(10) << beta 
                  << std::setw(15) << avg_energy 
                  << std::setw(15) << expected_energy
                  << std::setw(15) << avg_abs_mag
                  << std::setw(15) << expected_abs_mag
                  << "\n";
                  
        // Calculate relative errors
        double energy_error = std::abs(avg_energy - expected_energy) / std::abs(expected_energy);
        double mag_error = std::abs(avg_abs_mag - expected_abs_mag) / expected_abs_mag;
        
        // Add error indicators
        std::cout << "   " << (energy_error < 0.01 ? "✓" : "✗") 
                  << "   " << (mag_error < 0.01 ? "✓" : "✗") << std::endl;
    }
    
    std::cout << "\nTesting Monte Carlo steps for 3-atom chain...\n";
    
    // Now test that Monte Carlo simulation converges to the same results
    double test_beta = 1.0;
    IsingModel test_model(N, test_beta);
    MonteCarloSimulator simulator(10000, N);
    
    // Calculate expected values
    double J = 1.0;
    double Z = 2 * exp(2 * test_beta * J) + 4 * exp(0) + 2 * exp(-2 * test_beta * J);
    double expected_energy = (-2*J * 2 * exp(2*test_beta*J) + 0 * 4 * exp(0) + 2*J * 2 * exp(-2*test_beta*J)) / Z;
    double expected_abs_mag = (1.0 * 2 * exp(2*test_beta*J) + (1.0/3.0) * 4 * exp(0) + (1.0/3.0) * 2 * exp(-2*test_beta*J)) / Z;
    
    // Create directory for test data
    IsingUtils::createDirectory(SimulationConfig::getOutputBasePath());
    
    // Run an extended simulation
    double energy_sum = 0.0;
    double abs_mag_sum = 0.0;
    
    // First equilibrate
    std::cout << "Equilibrating for " + std::to_string(eq_steps) + " steps" + "\n";
    for (int i = 0; i < eq_steps; i++) {
        simulator.performSingleMCStep(test_model);
    }

    std::string filename = SimulationConfig::getOutputBasePath() + "test.csv";
    std::ofstream test_file(filename);
    test_file << "Sample,Energy,Magnetization\n";
    
    // Then sample
    int num_samples = 10000;
    std::cout << "Taking " + std::to_string(num_samples) + " measurements" << "\n";
    for (int i = 0; i < num_samples; i++) {
        simulator.performSingleMCStep(test_model);
        double energy = test_model.compute_energy();
        double mag = std::abs(test_model.compute_magnetization()) / N;  // Normalize by N
        
        energy_sum += energy;
        abs_mag_sum += mag;
        
        // Save to file every 100 steps to keep file size reasonable
        if (i % 100 == 0) {
            test_file << i << "," << energy << "," << mag << "\n";
        }
    }
    test_file.close();
    
    double mc_avg_energy = energy_sum / num_samples;
    double mc_avg_abs_mag = abs_mag_sum / num_samples;
    
    std::cout << "Monte Carlo results (beta = " + IsingUtils::formatDouble(test_beta) + "):\n";
    std::cout << "Energy: " + IsingUtils::formatDouble(mc_avg_energy) + 
                " (Expected: " + IsingUtils::formatDouble(expected_energy) + ")\n";
    std::cout << "Abs Mag: " + IsingUtils::formatDouble(mc_avg_abs_mag) + 
                " (Expected: " + IsingUtils::formatDouble(expected_abs_mag) + ")\n";
    
    // Calculate relative errors
    double mc_energy_error = std::abs(mc_avg_energy - expected_energy) / std::abs(expected_energy);
    double mc_mag_error = std::abs(mc_avg_abs_mag - expected_abs_mag) / expected_abs_mag;
    
    std::cout << "Equilibration Steps: " + std::to_string(eq_steps) << std::endl;
    std::cout << "Samples Used: " + std::to_string(num_samples) << "\n";
    std::cout << "Relative Errors - Energy: " + IsingUtils::formatDouble(mc_energy_error * 100) + 
                "%, Magnetization: " + IsingUtils::formatDouble(mc_mag_error * 100) + "%" << "\n";
    
    std::cout << "===== 3-Atom Model Test Complete =====\n";
}

void saveLattice(const IsingModel& model, const std::string& filename) {
    if (model.getDimension() != 2) {
        std::cout << "saveLattice is only for 2D models\n";
        return;
    }
    
    int grid_size = model.getGridSize();
    std::ofstream file(filename);

    
    // Write as a 2D grid of +1/-1 values
    for (int row = 0; row < grid_size; row++) {
        for (int col = 0; col < grid_size; col++) {
            file << model.getParticle2D(row, col).get_sigma();
            if (col < grid_size - 1) file << ",";
        }
        file << std::endl;
    }
    
    file.close();
    std::cout << "Saved lattice snapshot to " + filename << "\n";
}

void captureEvolution(IsingModel& model, int max_steps, double beta, int capture_interval) {
    if (model.getDimension() != 2) {
        std::cout << "captureEvolution is only for 2D models\n";
        return;
    }
    
    // Create output directory
    std::string output_dir = SimulationConfig::getDimensionPath(2) + "evolution/beta_" + 
                           IsingUtils::formatDouble(beta, 2);
    IsingUtils::createDirectory(output_dir);
    
    // Initialize simulator
    MonteCarloSimulator simulator(max_steps, model.getSize());
    
    // Fixed equilibration steps - determined through visualization analysis
    int eq_steps = SimulationConfig::getEquilibrationSteps(beta, 2);
    
    std::cout << "Capturing evolution for beta = " + IsingUtils::formatDouble(beta, 2) + 
                " with " + std::to_string(eq_steps) + " equilibration steps\n";
    
    // Re-initialize model for the actual capture
    model.randomize();
    
    // Create frames directory
    std::string frames_dir = output_dir + "/frames";
    IsingUtils::createDirectory(frames_dir);
    
    // Create metadata file
    std::ofstream metadata(output_dir + "/metadata.csv");
    
    metadata << "Step,Energy,Magnetization,Equilibrium" << std::endl;
    
    // Capture initial state
    std::string initial_frame = frames_dir + "/frame_0000.csv";
    saveLattice(model, initial_frame);
    
    double initial_energy = model.compute_energy() / model.getSize(); // Energy per site
    double initial_mag = std::abs(model.compute_magnetization()) / model.getSize(); // Magnetization per site
    metadata << "0," << initial_energy << "," << initial_mag << ",0" << std::endl;
    
    // Run simulation and capture frames
    int frame_count = 1;
    for (int step = 1; step <= max_steps; step++) {
        simulator.performSingleMCStep(model);
        
        // Capture frame at specified intervals
        if (step % capture_interval == 0 || step == max_steps) {
            // Format frame number with leading zeros
            std::string frame_num = IsingUtils::formatWithLeadingZeros(frame_count, 4);
            
            std::string frame_path = frames_dir + "/frame_" + frame_num + ".csv";
            saveLattice(model, frame_path);
            
            // Log energy and magnetization
            double energy = model.compute_energy() / model.getSize();
            double mag = std::abs(model.compute_magnetization()) / model.getSize();
            bool is_equilibrium = (step >= eq_steps);
            
            metadata << step << "," << energy << "," << mag << "," 
                     << (is_equilibrium ? 1 : 0) << std::endl;
            
            frame_count++;
        }
    }
    
    metadata.close();
    
    std::cout << "Captured " + std::to_string(frame_count) + " frames for beta = " + 
                IsingUtils::formatDouble(beta, 2) << "\n";
    std::cout << "Frames saved to: " + frames_dir << "\n";
}

} // namespace Analysis