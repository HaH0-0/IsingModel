#ifndef ISING_MODEL_H
#define ISING_MODEL_H

#include <vector>
#include <random>
#include "particle.h"

class IsingModel {
    private:
        std::vector<Particle> particles;
        std::mt19937 gen;

    public:
        int size; // number of particles 
        double beta; // constant beta
        double J; // Interation energy value


        IsingModel(int N, double beta, double interaction_energy = 1.0, int seed = 1);
        void initialize();

        std::vector<Particle>& getParticles();
        const Particle& getParticle(int index) const;

        double compute_energy();
        double compute_magnetization();
        double compute_delta_energy(int index);
        double compute_probability(double energy_change);

        // Copy constructor
        IsingModel(const IsingModel& other);
};




#endif