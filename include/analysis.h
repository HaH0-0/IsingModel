#ifndef ANALYSIS_H
#define ANALYSIS_H

#include <string>
#include <vector>
#include "ising_model.h"
#include "monte_carlo_simulator.h"


// Analyze equilibrium properties for a single beta value
void analyzeEquilibrium(int N, int max_steps, double beta);

//Perform convergence analysis to find sufficient number of configurations for a beta value
void runConvergenceAnalysis(int N, int max_steps, double beta);

// Analyze a range of beta values and produce summary statistics
void analyzeBetaRange(int N, int max_steps, double beta_min, double beta_max, int num_points);

// Create output directory if it doesn't exist
bool createOutput(const std::string& path);

#endif