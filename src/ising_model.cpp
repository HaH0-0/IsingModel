#include "ising_model.h"
#include <iostream>
#include <cmath>

IsingModel::IsingModel(int N, double beta, int dim, double interaction_energy, int seed)
    : gen(seed), total_size(N), beta(beta), J(interaction_energy), dimension(dim){
    
    // Validate dimension
    if (dimension != 1 && dimension != 2) {
        std::cerr << "Error: Dimension must be 1 or 2. Setting to 1." << std::endl;
        dimension = 1;
    }

    // For 2D, we need N to be a perfect square
    if (dimension == 2) {
        grid_size = (int) std::sqrt(N);

        if (grid_size * grid_size != N) {
            std::cerr << "Error: For 2D model, N must be a perfect square. "
            << "Adjusting N to" << grid_size * grid_size << std::endl;

            total_size = grid_size * grid_size;
        } 
    } else {
        grid_size = total_size; // For 1D, grid_size is the same as size;
    }

    particles.resize(total_size);
        
    randomize();
}  


void IsingModel::randomize() {
    
    std::uniform_int_distribution<int> dist(0, 1);

    for (auto& particle : particles) {
        particle.set_sigma(dist(gen) == 0 ? -1 : 1);
    }
    
}

int IsingModel::get_index(int row, int col) const {
    return row * grid_size + col;
}


std::vector<int> IsingModel::get_neighbors(int index) const {
    std::vector<int> neighbors;
    
    if (dimension == 1) {
        // 1D neighbors: left and right
        if (index > 0) neighbors.push_back(index - 1);  
        if (index < total_size - 1) neighbors.push_back(index + 1); 
    } else {
        // 2D neighbors: up, down, left, right
        int row = index / grid_size;
        int col = index % grid_size;
        
        // Up neighbor
        if (row > 0) neighbors.push_back(get_index(row - 1, col));
        
        // Down neighbor
        if (row < grid_size - 1) neighbors.push_back(get_index(row + 1, col));
        
        // Left neighbor
        if (col > 0) neighbors.push_back(get_index(row, col - 1));
        
        // Right neighbor
        if (col < grid_size - 1) neighbors.push_back(get_index(row, col + 1));
    }
    
    return neighbors;
}

double IsingModel::compute_energy() {
    double E = 0.0;

    if (dimension == 1) {
        for (int i = 0; i < total_size - 1; i++) {
            E += -J * particles[i].get_sigma() * particles[i + 1].get_sigma();
        }
    } else {
        for (int row = 0; row < grid_size; row++) {
            for (int col = 0; col < grid_size; col++) {
                int index = get_index(row, col);
                int sigma = particles[index].get_sigma();

                if (col < grid_size - 1) {
                    int right_index = get_index(row, col + 1);
                    E += -J * sigma * particles[right_index].get_sigma();
                }

                if (row < grid_size - 1) {
                    int down_index = get_index(row + 1, col);
                    E += -J * sigma * particles[down_index].get_sigma();
                }
            }
        }
    }    

    return E;
}

double IsingModel::compute_magnetization() {
    double M = 0.0;
    for (int i = 0; i < total_size; i++) {
        M += particles[i].get_sigma();
    }
    return M;
}

double IsingModel::compute_delta_energy(int index) {
    std::vector<int> neighbors = get_neighbors(index);
    int cur_sigma = particles[index].get_sigma();

    double sum_sigmas = 0.0;
    for (int index : neighbors) {
        sum_sigmas += particles[index].get_sigma();
    }

    double dE = 2 * J * cur_sigma * sum_sigmas;
    return dE;
}

double IsingModel::compute_probability(double energy_change) {
    double P = (energy_change <= 0) ? 1.0 : exp(-beta * energy_change);
    return P;
}

const Particle& IsingModel::getParticle(int index) const {
    return particles[index];
}

const Particle& IsingModel::getParticle2D(int row, int col) const {
    return particles[get_index(row, col)];
}
 
std::vector<Particle>& IsingModel::getParticles() {
    return particles;
}

int IsingModel::getDimension() const {
    return dimension;
}

int IsingModel::getGridSize() const {
    return grid_size;
}

int IsingModel::getSize() const {
    return total_size;
}

double IsingModel::getBeta() const {
    return beta;
}

double IsingModel::getJ() const {
    return J;
}

// Copy constructor
IsingModel::IsingModel(const IsingModel& other)
    : particles(other.particles), gen(other.gen), total_size(other.total_size), 
      beta(other.beta), J(other.J), dimension(other.dimension),
      grid_size(other.grid_size) {}


void IsingModel::setSpinAt(int index, int spin_value) {
    if (index >= 0 && index < particles.size()) {
        particles[index].set_sigma(spin_value);
    }
}
    
void IsingModel::resetSpins() {
    // Reset all spins to +1 or randomize them
    for (auto& particle : particles) {
        particle.set_sigma(1);
    }
}