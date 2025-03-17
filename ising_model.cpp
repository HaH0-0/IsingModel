#include "ising_model.h"
#include <iostream>
#include <cmath>

IsingModel::IsingModel(int N, double beta, double interaction_energy, int seed)
    : size(N), beta(beta), J(interaction_energy), gen(seed), dist(0, 1) {
    initialize();
}  


void IsingModel::initialize() {
    this->particles.reserve(size);
    for (int i = 0; i < size; i++) {
        this->particles.emplace_back((dist(gen) == 0) ? -1 : 1);
    }
}

double IsingModel::compute_energy() {
    double E = 0.0;
    for (int i = 0; i < size - 1; i++) {
        E += -J * particles[i].sigma * particles[i + 1].sigma;
    }
    return E;
}

double IsingModel::compute_magnetization() {
    double M = 0.0;
    for (int i = 0; i < size; i++) {
        M += particles[i].sigma;
    }
    return M;
}

double IsingModel::compute_delta_energy(int index) {
    int moment = 0;
    
    if (index > 0) {
        moment += particles[index - 1].sigma;
    } 
    if (index < size - 1) {
        moment += particles[index + 1].sigma;
    }

    double dE = 2 * J * particles[index].sigma * moment;
    return dE;
}

double IsingModel::compute_probability(double energy_change) {
    double P = (energy_change <= 0) ? 1.0 : exp(-beta * energy_change);
    return P;
}

std::vector<Particle>& IsingModel::getParticles() {
    return particles;
}