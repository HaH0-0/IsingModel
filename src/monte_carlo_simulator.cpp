#include "monte_carlo_simulator.h"
#include <iostream>
#include <cmath>
#include <algorithm>
#include <utils.h>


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


// Run a full simulation and save energy/magnetization at each step
void MonteCarloSimulator::runSimulation(IsingModel& model, std::ofstream& file) {
    // Write the file header
    file << "Step,Energy,Magnetization\n";

    for (int step = 0; step < max_steps; step++) {
        performSingleMCStep(model); // Perform MC update
 
        // Calculate current energy and magnetization
        double cur_energy = model.compute_energy();
        double cur_mag = model.compute_magnetization();

        // Save current data to the given file
        file << step << "," << cur_energy << "," << cur_mag << "\n";
    }
}


// Calculate the Standard Error of the Mean (SEM) for a sample of energies/magnetizations
double MonteCarloSimulator::calculateSEM(const std::vector<double>& samples) {
    return IsingUtils::calculateStandardError(samples);
}


// Estimate the number of configurations needed to get stable averages
int MonteCarloSimulator::findConfigs(IsingModel& modelTemplate, std::ofstream& convergenceFile, int eq_step, double eps) {
    // Determine max samples based on dimension
    int max_samples = SimulationConfig::getMaxSamples(modelTemplate.getDimension());

    std::vector<double> energies;
    std::vector<double> magnetizations;

    // Initialize variables to store previous stage statistics
    double prev_energy_sem = 0.0;  
    double prev_mag_sem = 0.0;

    // Write header for convergence data file output
    convergenceFile << "Samples,MeanEnergy,EnergyError,MeanMagnetization,MagnetizationError\n";

    for (int sample = 0; sample < max_samples; sample++) {
        // Create a new random model each time with the same parameters as from modelTemplate
        IsingModel model = modelTemplate; 
        model.randomize(); // Randomize spin configuration
      
        for (int i = 0; i < eq_step; i++) {
            performSingleMCStep(model);
        }

        // Measure and store energy and magnetization
        double energy = model.compute_energy() / model.getSize(); // Energy per site
        double mag = std::abs(model.compute_magnetization()) / model.getSize(); // Magnetization per site
        
        energies.push_back(energy);
        magnetizations.push_back(mag);

        // If sample is larger 50, we start collecting
        if (sample > 50) {
            // Compute means 
            double mean_energy = IsingUtils::calculateMean(energies);
            double mean_mag = IsingUtils::calculateMean(magnetizations);

            // Compute standard errors
            double energy_sem = calculateSEM(energies);
            double mag_sem = calculateSEM(magnetizations);

            // Save data to CSV file for visualization
            convergenceFile << (sample + 1) << "," << mean_energy << "," 
            << energy_sem << "," << mean_mag << "," << mag_sem << "\n";

            // check if we've reached convergence
            // Compare relative change in SEM to previous check
            double energy_sem_change = fabs(energy_sem - prev_energy_sem) / prev_energy_sem;
            double mag_sem_change = fabs(mag_sem - prev_mag_sem) / prev_mag_sem;

            // If both SEM values are stable enough, return the current number of configs
            if (energy_sem_change < eps && mag_sem_change < eps) {
                return sample + 1;
            }

            // Store current SEMS for next comparison
            prev_energy_sem = energy_sem;
            prev_mag_sem = mag_sem;
        }
    }

    return max_samples;  // Return max if no convergence found
}


int MonteCarloSimulator::getMaxSteps() const {
    return max_steps;
}