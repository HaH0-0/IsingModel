#ifndef ANALYSIS_H
#define ANALYSIS_H

#include <string>
#include <vector>
#include <map>
#include "ising_model.h"
#include "monte_carlo_simulator.h"
#include "config.h"

/**
 * Analysis module for the Ising model simulations
 * Provides various analysis functions to study model properties
 */
namespace Analysis {

    /**
     * Result structure for beta range analysis
     */
    struct BetaAnalysisResult {
        double beta;
        int equilibrium_steps;
        int sufficient_configs;
        double mean_energy;
        double mean_magnetization;
    };

    // Analyze equilibrium properties for a single beta value
    void analyzeEquilibrium(int N, int max_steps, double beta, int dimension = 1);

    //Perform convergence analysis to find sufficient number of configurations
    void runConvergenceAnalysis(int N, int max_steps, double beta, int dimension = 1, 
                               double eps = SimulationConfig::DEFAULT_EPSILON);

                              
    // Analyze a range of beta values and produce summary statistics
    std::vector<BetaAnalysisResult> analyzeBetaRange(
        int N, int max_steps, double beta_min, double beta_max, 
        int num_points, int dimension = 1);

    //Test the model implementation using a 3-atom system with known solutions
    void testThreeAtomModel(int eq_steps = 10000);
    
    //Create a snapshot of the 2D lattice state
    void saveLattice(const IsingModel& model, const std::string& filename);


    // Capture lattice states during simulation for visualization
    void captureEvolution(IsingModel& model, int max_steps, double beta, int capture_interval = 50);
}

#endif