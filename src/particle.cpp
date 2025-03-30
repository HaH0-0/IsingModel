#include "particle.h"

Particle::Particle(int initial_moment) : sigma(initial_moment) {};

void Particle::flip() {
    this->sigma *= -1;
}

int Particle::get_sigma() const {
    return sigma;
}