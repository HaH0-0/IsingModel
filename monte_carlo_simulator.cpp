#include "monte_carlo_simulator.h"
#include <iostream>
#include <fstream>
#include <cmath>
#include <algorithm>


MonteCarloSimulator::MonteCarloSimulator(int steps, int model_size, int seed) 
    : max_steps(steps), gen(seed), 
        index_dist(0, model_size - 1), 
        prob_dist(0.0, 1.0) {}


// Perform a single Monte Carlo step using the algorithm given
void MonteCarloSimulator::performSingleMCStep(IsingModel& model) {
    std::vector<Particle>& particles = model.getParticles();

    int index = index_dist(gen); // Choose a random spin
    double dE = model.compute_delta_energy(index); // Calculate change in energy if flipped
    double P = model.compute_probability(dE); // Compute the flip acceptance probability

    // Accept or reject the flip based on a randomly generated probability
    if (prob_dist(gen) < P) {
        particles[index].flip();
    }
}

// Calculate the size of the sliding window for equilibrium checking
int MonteCarloSimulator::calculateWindowSize(const IsingModel& model) {
    int base_size = model.size;
    double beta = model.beta;

    // Window size grows at low beta, shrinks at high beta
    int window_size = base_size * (1 + 5 * exp(-beta));

    // Clamp window size between base_size and 5000 for stability 
    window_size = std::max(base_size, std::min(5000, window_size));

    return window_size;
}

// Check whether the energy has stabilized (i.e., equilibrium is reached)
bool MonteCarloSimulator::checkEquilibrium(std::deque<double> history, double beta) {
    double mean = 0.0;
    for (auto e : history) {
        mean += e;
    }
    // Compute mean energy in the window
    mean /= history.size();

    double variance = 0.0;
    for (auto e : history) {
        variance += (e - mean) * (e - mean);
    }
    // Compute variance 
    variance /= history.size();

    //coefficient of variation (relative standard deviation)
    double cv = sqrt(variance) / fabs(mean);
    // Adaptive threshold based on beta (tightens at high beta)
    double max_cv = 0.1 + 0.2 * exp(-5 * beta);
    // Return true if energy is stable enough (cv below threshold)
    return (cv < max_cv);
}

// Determine the number of MC steps required ("sufficient") to reach equilibrium
// The parameter "model" is passed by value, so it would not modify the original model
int MonteCarloSimulator::findMCSteps(IsingModel model) {
    std::deque<double> energy_history; // Deque to store a sliding window for energies
    int window_size = calculateWindowSize(model); // Compute suitable window size for the model
    int consecutive_detections = 0;
    int required_detections = 5;
    int check_interval = 50;

    for (int step = 0; step < max_steps; step++) {
        performSingleMCStep(model); // Perform MC update
        double cur_energy = model.compute_energy(); // Record current energy
        energy_history.push_back(cur_energy); // Add to the sliding window

        if ((int) energy_history.size() > window_size) {
            energy_history.pop_front(); // Keep window size fixed
            

            if (step % check_interval == 0) {
                // Check if energy fluctuations are small so equilibrium is reached
                bool equilibrium = checkEquilibrium(energy_history, model.beta);
                if (equilibrium) {
                    consecutive_detections++;
                } else {
                    consecutive_detections = 0;
                }

                if (consecutive_detections >= required_detections) {
                    return step;
                }
            }
        }
    }

    // Return max_steps if no equilibrium found
    return max_steps;
}


// Run a full simulation and save energy/magnetization at each step
void MonteCarloSimulator::runSimulation(IsingModel& model, std::ofstream& file, int MCSteps) {
    // Write the file header
    file << "Step,Energy,Magnetization,Equilibrium\n";

    for (int step = 0; step < max_steps; step++) {
        performSingleMCStep(model); // Perform MC update
 
        double cur_energy = model.compute_energy();
        
        // Mark whether this step is after equilibrium step
        bool is_equilibrium = (step >= MCSteps);
        
        // Save current data to the given file
        file << step << "," << cur_energy << "," 
        << model.compute_magnetization() << "," 
        << (is_equilibrium ? 1 : 0) << "\n";
    }
}


// Calculate the Standard Error of the Mean (SEM) for a sample of energies/magnetizations
double MonteCarloSimulator::calculateSEM(const std::vector<double>& samples) {
    double mean = 0.0;
    for (auto value : samples) {
        mean += value;
    }
    mean /= samples.size(); // Calculate mean
    
    double variance = 0.0;
    for (auto value : samples) {
        variance += (value - mean) * (value - mean);
    }
    variance /= (samples.size() - 1);  // Use N-1 for sample variance
    
    return sqrt(variance / samples.size()); // SEM = sqrt(variance/N)
}


// Estimate the number of configurations needed to get stable averages
int MonteCarloSimulator::findConfigs(const IsingModel& modelTemplate, std::ofstream& convergenceFile, double eps, int max_samples) {
    std::vector<double> energies;
    std::vector<double> magnetizations;

    // Initialize with high values
    double prev_energy_sem = 1.0;  
    double prev_mag_sem = 1.0;

    // Write header for convergence data file output
    convergenceFile << "Samples,MeanEnergy,EnergyError,MeanMagnetization,MagnetizationError\n";

    for (int sample = 0; sample < max_samples; sample++) {
        // Create a new random model each time with the same parameters as from modelTemplate
        IsingModel model = modelTemplate; 
        model.initialize(); // Randomly initialize spin configuration

        // Equilibrate this model
        int MCSteps = findMCSteps(model);
        for (int i = 0; i < MCSteps; i++) {
            performSingleMCStep(model);
        }

        // Measure and stor energy and magnetization
        energies.push_back(model.compute_energy());
        magnetizations.push_back(model.compute_magnetization());

        // Every 10 samples (or at the final one), compute convergence stats
        if ((sample + 1) % 10 == 0 || sample == max_samples - 1) {
            // Compute means
            double mean_energy = 0.0;
            for (auto e : energies) mean_energy += e;
            mean_energy /= energies.size();

            double mean_mag = 0.0;
            for (auto m : magnetizations) mean_mag += m;
            mean_mag /= magnetizations.size();

            // Compute standard errors
            double energy_sem = calculateSEM(energies);
            double mag_sem = calculateSEM(magnetizations);

            // Save data to CSV file for visualization
            convergenceFile << (sample + 1) << "," << mean_energy << "," 
            << energy_sem << "," << mean_mag << "," << mag_sem << "\n";

            // After a minimum number of samples (50), check if we've reached convergence
            if (sample >= 50) {
                // Compare relative change in SEM to previous check
                double energy_sem_change = fabs(energy_sem - prev_energy_sem) / prev_energy_sem;
                double mag_sem_change = fabs(mag_sem - prev_mag_sem) / prev_mag_sem;

                // If both SEM values are stable enough, return the current number of configs
                if (energy_sem_change < eps && mag_sem_change < eps) {
                    return sample + 1;
                }
            }

            // Store current SEMS for next comparison
            prev_energy_sem = energy_sem;
            prev_mag_sem = mag_sem;
        }
    }

    return max_samples;  // Return max if no convergence found
}
