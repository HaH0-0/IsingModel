#ifndef MONTE_CARLO_SIMULATOR_H
#define MONTE_CARLO_SIMULATOR_H

#include "ising_model.h"
#include <random>
#include <deque>
#include <vector>
#include <fstream>

class MonteCarloSimulator {
    private:
        int max_steps;
        std::mt19937 gen;
        std::uniform_int_distribution<int> index_dist;
        std::uniform_real_distribution<double> prob_dist;

    public:

        MonteCarloSimulator(int steps, int model_size, int seed=1234);
        
        void performSingleMCStep(IsingModel& model);
        bool checkEquilibrium(std::deque<double> history, double threshold);
        int findMCSteps(IsingModel& model, bool preserve=true);
        void runSimulation(IsingModel& model, std::ofstream& file, int MCSteps);

        double calculateSEM(const std::vector<double>& samples);
        int findConfigs(IsingModel& model, std::ofstream& convergeceFile,
        double eps = 0.001, int max_samples = 5000);
};



#endif