#ifndef PARTICLE_H
#define PARTICLE_H

class Particle {
    private:
        int sigma; // +1 or -1 (magnetic moment)

    public:
        Particle() : sigma(1) {} 
        Particle(int initial_moment);
        void flip(); // Flip the magnetic moment of the particle
        void set_sigma(int sigma); // Set the current magnetic moment to sigma
        int get_sigma() const; // Get the current magnetic moment
};

#endif