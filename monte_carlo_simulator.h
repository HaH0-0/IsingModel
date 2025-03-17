#ifndef MONTE_CARLO_SIMULATOR_H
#define MONTE_CARLO_SIMULATOR_H

#include "ising_model.h"

class MonteCarloSimulator {
    public:
        int num_steps;
        std::mt19937 gen;
        std::uniform_int_distribution<int> index_dist;
        std::uniform_real_distribution<double> prob_dist;

        MonteCarloSimulator(int steps, int model_size, int seed=1234);

        void run(IsingModel& model);
};



#endif