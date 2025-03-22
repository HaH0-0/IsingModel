#ifndef MONTE_CARLO_SIMULATOR_H
#define MONTE_CARLO_SIMULATOR_H

#include "ising_model.h"
#include <deque>

class MonteCarloSimulator {
    public:
        int max_steps;
        std::mt19937 gen;
        std::uniform_int_distribution<int> index_dist;
        std::uniform_real_distribution<double> prob_dist;

        MonteCarloSimulator(int steps, int model_size, int seed=1234);
        
        void performSingleMCStep(IsingModel &model);
        int calculateWindowSize(const IsingModel &model);
        bool checkEquilibrium(std::deque<double> history, double beta);
        int findMCSteps(IsingModel model);
        void runSimulation(IsingModel &model, std::ofstream &file, int MCSteps);
};



#endif