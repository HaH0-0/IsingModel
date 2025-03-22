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

    for (int step = 0; step < max_steps; step++) {
        performSingleMCStep(model); // Perform MC update
        double cur_energy = model.compute_energy(); // Record current energy
        energy_history.push_back(cur_energy); // Add to the sliding window

        if ((int) energy_history.size() > window_size) {
            energy_history.pop_front(); // Keep window size fixed
            
            // Check if energy fluctuations are small so equilibrium is reached
            bool equilibrium = checkEquilibrium(energy_history, model.beta);
            if (equilibrium) {
                return step; // Return number of steps at which equilibrium is detected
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
        double cur_magnetization = model.compute_magnetization();
        
        // Mark whether this step is after equilibrium step
        bool is_equilibrium = (step >= MCSteps);
        
        // Sacve current data to the given file
        file << step << "," << cur_energy << "," 
        << model.compute_magnetization() << "," 
        << (is_equilibrium ? 1 : 0) << "\n";
    }
}
