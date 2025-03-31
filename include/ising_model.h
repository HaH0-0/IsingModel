#ifndef ISING_MODEL_H
#define ISING_MODEL_H

#include <vector>
#include <random>
#include "particle.h"

class IsingModel {
    private:
        std::vector<Particle> particles;
        std::mt19937 gen;
        int dimension; // 1 for 1D, 2 for 2D
        int grid_size; // For 2D, length of a side (sqrt size)
        int total_size; // number of particles 
        double beta; // constant beta
        double J; // Interation energy value

        // helper method for 2d indexing
        int get_index(int row, int col) const;
        // Get incidces of neighbors based on dimension
        std::vector<int> get_neighbors(int index) const;

    public:
        IsingModel(int N, double beta, int dim = 1, double interaction_energy = 1.0, int seed = 123);
        
        // Copy constructor
        IsingModel(const IsingModel& other);
        void randomize();
        void setSpinAt(int index, int spin_value);
        void resetSpins();

        std::vector<Particle>& getParticles();
        const Particle& getParticle(int index) const;
        const Particle& getParticle2D(int row, int col) const;

        double compute_energy();
        double compute_magnetization();
        double compute_delta_energy(int index);
        double compute_probability(double energy_change);

        // Get the dimension of the model (1 or 2)
        int getDimension() const;
        // Get the grid size (for 2D)
        int getGridSize() const;
        int getSize() const;
        double getBeta() const;
        double getJ() const;
        


};

#endif