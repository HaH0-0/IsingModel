#ifndef ISING_MODEL_H
#define ISING_MODEL_H

#include <vector>
#include <random>
#include "particle.h"

class IsingModel {
    public:
        int size; // number of particles 

        double beta; // constant beta
        double J;


        std::vector<Particle> particles;
        
        std::mt19937 gen;
        std::uniform_int_distribution<int> dist;

        IsingModel(int N, double beta, double interaction_energy = 1.0, int seed = 1234);
        void initialize();
        double compute_energy();
        double compute_magnetization();
        double compute_delta_energy(int index);
        double compute_probability(double energy_change);
        std::vector<Particle>& getParticles();
};




#endif