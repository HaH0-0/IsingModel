#include "ising_model.h"
#include <iostream>
#include <cmath>

IsingModel::IsingModel(int N, double beta, double interaction_energy, int seed)
    : gen(seed), size(N), beta(beta), J(interaction_energy) {
    initialize();
}  


void IsingModel::initialize() {
    
    std::uniform_int_distribution<int> dist(0, 1);
    particles.clear();
    particles.reserve(size);
    for (int i = 0; i < size; ++i) {
        particles.emplace_back((dist(gen) == 0) ? -1 : 1);
    }
    
}


double IsingModel::compute_energy() {
    double E = 0.0;
    for (int i = 0; i < size - 1; i++) {
        E += -J * particles[i].get_sigma() * particles[i + 1].get_sigma();
    }
    return E;
}

double IsingModel::compute_magnetization() {
    double M = 0.0;
    for (int i = 0; i < size; i++) {
        M += particles[i].get_sigma();
    }
    return M;
}

double IsingModel::compute_delta_energy(int index) {
    int moment = 0;
    
    if (index > 0) {
        moment += particles[index - 1].get_sigma();
    } 
    if (index < size - 1) {
        moment += particles[index + 1].get_sigma();
    }

    double dE = 2 * J * particles[index].get_sigma() * moment;
    return dE;
}

double IsingModel::compute_probability(double energy_change) {
    double P = (energy_change <= 0) ? 1.0 : exp(-beta * energy_change);
    return P;
}

const Particle& IsingModel::getParticle(int index) const {
    return particles[index];
}
 
std::vector<Particle>& IsingModel::getParticles() {
    return particles;
}

IsingModel::IsingModel(const IsingModel& other)
    : particles(other.particles), gen(other.gen), size(other.size), 
    beta(other.beta), J(other.J) {}