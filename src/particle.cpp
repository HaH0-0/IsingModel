#include "particle.h"
#include <stdexcept>

Particle::Particle(int initial_moment) {
    set_sigma(initial_moment);
}

void Particle::flip() {
    this->sigma *= -1;
}

void Particle::set_sigma(int sigma) {
    if (sigma != 1 && sigma != -1) {
        throw std::invalid_argument("Spin state must be either +1 or -1");
    }
    this->sigma = sigma;
}

int Particle::get_sigma() const {
    return sigma;
}