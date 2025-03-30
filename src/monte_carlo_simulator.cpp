#include "monte_carlo_simulator.h"
#include <iostream>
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


// Check whether the energy has stabilized (i.e., equilibrium is reached)
bool MonteCarloSimulator::checkEquilibrium(std::deque<double> history, double threshold) {
    double m = history.size() / 2;

    double mean1 = 0;
    for (int i = 0; i < m; i++) {
        mean1 += history[i];
    }
    mean1 /= m;

    double mean2 = 0;
    for (unsigned i = m; i < history.size(); i++) {
        mean2 += history[i];
    }
    mean2 /= (history.size() - m);


    // Check relative stability (adaptive scale)
    double relative_change = std::abs(mean1 - mean2) / std::abs(mean2);

    return relative_change < threshold;
}


// Determine the number of MC steps required ("sufficient") to reach equilibrium
// The parameter "model" is passed by value, so it would not modify the original model
int MonteCarloSimulator::findMCSteps(IsingModel& model, bool preserve) {    
    // If we need to preserve the original, work on a copy
    if (preserve) {
        IsingModel copy_model(model);
        return findMCSteps(copy_model, false); // Recursively call with preserve=false
    }
    
    std::deque<double> energy_history;
    int window_size = 1000;         
    int check_interval = 100;        

    const double relative_tolerance = 0.03;  // 3% relative change in energy
    int consecutive_checks_needed = 3;      
    int consecutive_checks = 0;

    for (int step = 0; step < max_steps; step++) {
        performSingleMCStep(model);
        double cur_energy = model.compute_energy();
        energy_history.push_back(cur_energy);

        if ((int) energy_history.size() > window_size)
            energy_history.pop_front();

        // Only check at intervals after enough steps collected
        if (step % check_interval == 0 && (int) energy_history.size() == window_size) {
            
            bool equilibrium = checkEquilibrium(energy_history, relative_tolerance);

            if (equilibrium) {
                consecutive_checks++;
            } else {
                consecutive_checks = 0;
            }

            if (consecutive_checks >= consecutive_checks_needed) {
                return step;
            }
        }
    }

    return max_steps; // return max_steps if no equilibrium is detected
}


// Run a full simulation and save energy/magnetization at each step
void MonteCarloSimulator::runSimulation(IsingModel& model, std::ofstream& file, int MCSteps) {
    // Write the file header
    file << "Step,Energy,Magnetization,Equilibrium\n";

    for (int step = 0; step < max_steps; step++) {
        performSingleMCStep(model); // Perform MC update
 
        // Calculate current energy and magnetization
        double cur_energy = model.compute_energy();
        double cur_mag = model.compute_magnetization();

        // Mark whether this step is after equilibrium step
        bool is_equilibrium = (step >= MCSteps);
        
        // Save current data to the given file
        file << step << "," << cur_energy << "," 
        << cur_mag << "," 
        << (is_equilibrium ? 1 : 0) << "\n";
    }
}


// Calculate the Standard Error of the Mean (SEM) for a sample of energies/magnetizations
double MonteCarloSimulator::calculateSEM(const std::vector<double>& samples) {
    // Calculate mean
    double mean = 0.0;
    for (auto value : samples) {
        mean += value;
    }
    mean /= samples.size(); 
    
    // Calculate variance
    double variance = 0.0;
    for (auto value : samples) {
        variance += (value - mean) * (value - mean);
    }
    variance /= (samples.size() - 1);  // Use N-1 for sample variance
    
    return sqrt(variance / samples.size()); // SEM = sqrt(variance/N)
}


// Estimate the number of configurations needed to get stable averages
int MonteCarloSimulator::findConfigs(IsingModel& modelTemplate, std::ofstream& convergenceFile, double eps, int max_samples) {
    std::vector<double> energies;
    std::vector<double> magnetizations;
    std::vector<int> equilibrium_steps;

    // Initialize variables to store previous stage statistics
    double prev_energy_sem = 0.0;  
    double prev_mag_sem = 0.0;

    // Write header for convergence data file output
    convergenceFile << "Samples,MeanEnergy,EnergyError,MeanMagnetization,MagnetizationError,MeanEquilibriumSteps\n";

    for (int sample = 0; sample < max_samples; sample++) {
        // Create a new random model each time with the same parameters as from modelTemplate
        IsingModel model = modelTemplate; 
        model.initialize(); // Randomly initialize spin configuration

        // Equilibrate this model and save equilibrium steps
        int MCSteps = findMCSteps(model, false);
        //int MCSteps = 10000;
      
        // for (int i = 0; i < MCSteps; i++) performSingleMCStep(model);
        equilibrium_steps.push_back(MCSteps);

        // Measure and stor energy and magnetization
        energies.push_back(model.compute_energy());
        magnetizations.push_back(model.compute_magnetization());

        // Every 10 samples (or at the final one), compute convergence stats
        if ((sample + 1) % 10 == 0 || sample == max_samples - 1) {
            // Compute means 
            double mean_energy = 0.0;
            double mean_mag = 0.0;
            double mean_eq_steps = 0.0;
            
            for (auto e : energies) mean_energy += e;
            for (auto m : magnetizations) mean_mag += m;
            for (auto s : equilibrium_steps) mean_eq_steps += s;
            
            mean_energy /= energies.size();
            mean_mag /= magnetizations.size();
            mean_eq_steps /= equilibrium_steps.size();

            // Compute standard errors
            double energy_sem = calculateSEM(energies);
            double mag_sem = calculateSEM(magnetizations);

            // Save data to CSV file for visualization
            convergenceFile << (sample + 1) << "," << mean_energy << "," 
            << energy_sem << "," << mean_mag << "," << mag_sem << ","
            << mean_eq_steps << "\n";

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
