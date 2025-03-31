#ifndef MONTE_CARLO_SIMULATOR_H
#define MONTE_CARLO_SIMULATOR_H

#include "ising_model.h"
#include "config.h"
#include <random>
#include <deque>
#include <vector>
#include <fstream>

/**
 * Result structure to store simulation results
 */
struct SimulationResult {
    double mean_energy;          // Mean energy per particle
    double energy_error;         // Standard error of energy
    double mean_magnetization;   // Mean absolute magnetization per particle
    double magnetization_error;  // Standard error of magnetization
    int samples;                 // Number of samples used

    SimulationResult() : 
        mean_energy(0.0), 
        energy_error(0.0), 
        mean_magnetization(0.0), 
        magnetization_error(0.0),
        samples(0) {}
};


class MonteCarloSimulator {
    private:
        int max_steps;
        std::mt19937 gen;
        std::uniform_int_distribution<int> index_dist;
        std::uniform_real_distribution<double> prob_dist;

    public:
        // Constructor
        MonteCarloSimulator(int steps, int model_size, int seed=SimulationConfig::DEFAULT_SEED);
        
        // Sigle algorithm step
        void performSingleMCStep(IsingModel& model);
        // Run an algorithm simulation
        void runSimulation(IsingModel& model, std::ofstream& file);
        // Calculate standard error
        double calculateSEM(const std::vector<double>& samples);
        int findConfigs(IsingModel& model, std::ofstream& convergeceFile,int eq_step = 10000, double eps = SimulationConfig::DEFAULT_EPSILON);
        
    
        int getMaxSteps() const;


};



#endif