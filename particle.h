#ifndef PARTICLE_H
#define PARTICLE_H

class Particle {
    public:
        int sigma; // +1 or -1 (magnetic moment)

        Particle(int initial_moment);
        void flip();
};

#endif