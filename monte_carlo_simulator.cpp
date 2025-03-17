#include "monte_carlo_simulator.h"
#include <iostream>
#include <fstream>
#include <cmath>



MonteCarloSimulator::MonteCarloSimulator(int steps, int model_size, int seed) 
    : num_steps(steps), gen(seed), 
        index_dist(0, model_size - 1), 
        prob_dist(0.0, 1.0) {}



void MonteCarloSimulator::run(IsingModel& model) {
    std::vector<Particle>& particles = model.getParticles();
    std::ofstream file("ising_results.csv");
    file << "Step,Energy,Magnetization\n";

    for (int step = 0; step < num_steps; step++) {
        
        int index = index_dist(gen);
        double dE = model.compute_delta_energy(index);

        double P = model.compute_delta_energy(dE);

        if (prob_dist(gen) < P) {
            particles[index].flip();
        }

        if (step % 10 == 0) {
            file << step << "," << model.compute_energy() << "," << model.compute_magnetization() << "\n";
        }
    }

    file.close();
    std::cout << "Simulation complete! Data saved.\n"; 
}