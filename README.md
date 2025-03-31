# Ising Model Monte Carlo Simulation

## Overview

This project implements a comprehensive Monte Carlo simulation of the Ising model in both 1D and 2D configurations. The Ising model is a fundamental mathematical model in statistical mechanics used to study phase transitions and magnetic behavior in materials.

## Features

- **Dimensions**: Supports both 1D and 2D Ising model simulations
- **Monte Carlo Sampling**: Implements the Metropolis algorithm for configuration sampling
- **Detailed Analysis**:
  - Equilibrium state determination
  - Convergence analysis
  - Energy and magnetization calculations
  - Visualization of system evolution

## Project Structure

### Main Components
- `ising_model.cpp/.h`: Core Ising model implementation
- `monte_carlo_simulator.cpp/.h`: Monte Carlo simulation logic
- `analysis.cpp/.h`: Statistical analysis and data processing
- `main.cpp`: Simulation runner
- `particle.cpp/.h`: Individual spin particle representation

### Simulation Parameters
- Configurable inverse temperature (β)
- Interaction energy (J)
- System size and dimension
- Random seed for reproducibility

### Visualization
- Python visualization scripts (`vis.py`)
- Generates plots for:
  - Energy vs. β
  - Magnetization vs. β
  - Lattice configurations at different temperatures

## Prerequisites

### C++ Requirements
- C++17 compatible compiler (g++)
- Standard C++ libraries

### Python Requirements
- Python 3.7+
- NumPy
- Pandas
- Matplotlib

## Installation and Setup

1. Clone the repository
2. Compile the C++ simulation:
   ```bash
   make
   ```

3. Run the simulation:
   ```bash
   make run
   ```

4. Visualize results:
   ```bash
   python vis.py
   ```

## Configuration

Modify simulation parameters in:
- `config.cpp/.h`: Global simulation settings
- `main.cpp`: Specific simulation runs

## Visualization Options

Use the Python visualization script with various flags:
```bash
python vis.py                      # Process all data
python vis.py --file <specific_file>  # Process a specific file
python vis.py --type configurations --betas 0.1,0.5,1.0  # Custom beta values
```

## Key Algorithms

- **Metropolis Algorithm**: Probabilistic spin flip based on energy change
- **Monte Carlo Sampling**: Random configuration generation
- **Statistical Analysis**: Mean, variance, and standard error calculations

## Output

- CSV files with simulation data
- PNG plots of system properties
- Lattice configuration snapshots

## Example Outputs

1. Energy and magnetization vs. inverse temperature
2. Spin configuration visualizations
3. Convergence analysis plots


## Limitations

- Assumes discrete +1/-1 spin states
- Limited to nearest-neighbor interactions
- Computational complexity increases with system size
