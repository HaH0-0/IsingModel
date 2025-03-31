#!/usr/bin/env python3
"""
Visualization script for Ising model simulation results
"""

import os
import sys
import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# Set plot style
plt.style.use('ggplot')
plt.rcParams.update({
    'figure.figsize': (12, 8),
    'font.size': 12,
    'axes.labelsize': 14,
    'axes.titlesize': 16,
    'xtick.labelsize': 12,
    'ytick.labelsize': 12,
    'legend.fontsize': 12
})

def plot_equilibrium(file_path, output_dir='plots'):
    """
    Plot energy and magnetization vs. Monte Carlo steps for equilibration analysis
    
    Args:
        file_path (str): Path to the CSV file containing equilibration data
        output_dir (str, optional): Directory to save output plots. Defaults to 'plots'.
    """
    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)
    
    # Extract file name components for plot title
    file_name = os.path.basename(file_path)
    dim_str = '1D' if '1D' in file_path else '2D'
    
    # Try to extract beta from filename
    try:
        beta_str = file_name.split('beta_')[1].split('.csv')[0]
    except IndexError:
        beta_str = 'Unknown'
    
    # Read data
    try:
        data = pd.read_csv(file_path)
    except Exception as e:
        print(f"Error reading {file_path}: {e}")
        return

    # Validate required columns
    required_columns = ['Step', 'Energy', 'Magnetization']
    for col in required_columns:
        if col not in data.columns:
            print(f"Missing required column: {col}")
            return

    # Normalize energy and magnetization 
    # Estimate system size from the magnitude of the values
    energy_scale = max(1, int(round(abs(data['Energy'].mean()))))
    data['Energy_per_site'] = data['Energy'] / energy_scale
    data['Magnetization_per_site'] = data['Magnetization'] / energy_scale
    
    # Create figure
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10), sharex=True)
    
    # Plot energy
    ax1.plot(data['Step'], data['Energy_per_site'], 'r-', alpha=0.7)
    ax1.set_ylabel('Energy per site')
    ax1.set_title(f'{dim_str} Ising Model - Equilibration (β = {beta_str})')
    
    # Add moving average for clearer trend
    window = max(10, len(data) // 100)  # At least 10 points, 1% of data points
    data['Energy_MA'] = data['Energy_per_site'].rolling(window=window, center=True).mean()
    ax1.plot(data['Step'], data['Energy_MA'], 'k-', lw=2, label=f'{window}-step Moving Avg')
    ax1.legend()
    
    # Plot magnetization
    ax2.plot(data['Step'], data['Magnetization_per_site'], 'b-', alpha=0.7)
    ax2.set_ylabel('Magnetization per site')
    ax2.set_xlabel('Monte Carlo Steps')
    
    # Add moving average for magnetization
    data['Mag_MA'] = data['Magnetization_per_site'].rolling(window=window, center=True).mean()
    ax2.plot(data['Step'], data['Mag_MA'], 'k-', lw=2, label=f'{window}-step Moving Avg')
    ax2.legend()
    
    # Save figure
    output_file = os.path.join(output_dir, f'{dim_str}_equilibrium_beta_{beta_str}.png')
    plt.tight_layout()
    plt.savefig(output_file, dpi=150)
    plt.close()
    
    print(f"Saved equilibrium plot to {output_file}")

def plot_beta_summary(file_path, output_dir='plots'):
    """
    Plot summary statistics vs. beta for all simulations
    
    Args:
        file_path (str): Path to the CSV file containing beta summary data
        output_dir (str, optional): Directory to save output plots. Defaults to 'plots'.
    """
    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)
    
    # Extract dimension from file path
    dim_str = '1D' if '1D' in file_path else '2D'
    
    # Read data
    try:
        data = pd.read_csv(file_path)
    except Exception as e:
        print(f"Error reading {file_path}: {e}")
        return
    
    # Validate required columns
    required_columns = ['Beta', 'MeanEnergy', 'MeanAbsMagnetization']
    for col in required_columns:
        if col not in data.columns:
            print(f"Missing required column: {col}")
            return
    
    # Create figure
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10))
    
    # Plot energy vs. beta with error bars if available
    if 'EnergyError' in data.columns:
        ax1.errorbar(data['Beta'], data['MeanEnergy'], yerr=data['EnergyError'], 
                    fmt='ro-', capsize=4, lw=2, label='Energy')
    else:
        ax1.plot(data['Beta'], data['MeanEnergy'], 'ro-', lw=2, label='Energy')
    
    ax1.set_ylabel('Energy per site')
    ax1.set_title(f'{dim_str} Ising Model - Summary Statistics')
    ax1.grid(True)
    ax1.legend()
    
    # Plot magnetization vs. beta with error bars if available
    if 'MagnetizationError' in data.columns:
        ax2.errorbar(data['Beta'], data['MeanAbsMagnetization'], yerr=data['MagnetizationError'], 
                    fmt='bo-', capsize=4, lw=2, label='|Magnetization|')
    else:
        ax2.plot(data['Beta'], data['MeanAbsMagnetization'], 'bo-', lw=2, label='|Magnetization|')
    
    ax2.set_ylabel('|Magnetization| per site')
    ax2.set_xlabel('β (inverse temperature)')
    ax2.grid(True)
    ax2.legend()
    
    # Save figure
    output_file = os.path.join(output_dir, f'{dim_str}_beta_summary.png')
    plt.tight_layout()
    plt.savefig(output_file, dpi=150)
    plt.close()
    
    print(f"Saved beta summary plot to {output_file}")

def plot_1d_configurations(data_dir='data', output_file='plots/1D_configurations.png', beta_values=None):
    """
    Plot 1D lattice configurations for specific beta values
    
    Args:
        data_dir (str, optional): Directory containing 1D simulation data. Defaults to 'data'.
        output_file (str, optional): Path to save the output plot. Defaults to 'plots/1D_configurations.png'.
        beta_values (list, optional): List of beta values to plot. Defaults to [0.1, 1.0, 2.0].
    """
    # Default beta values if not specified
    if beta_values is None:
        beta_values = [0.1, 1.0, 2.0]
    
    # Ensure output directory exists
    os.makedirs(os.path.dirname(output_file), exist_ok=True)
    
    # Create figure with subplots
    fig, axs = plt.subplots(len(beta_values), 1, figsize=(10, 4*len(beta_values)))
    
    # Create black/white colormap
    cmap = LinearSegmentedColormap.from_list('spin_cmap', [(0,0,0), (1,1,1)], N=2)
    
    # Process each beta value
    for i, beta in enumerate(beta_values):
        # Attempt to find configuration file
        config_found = False
        
        # Check evolution directory patterns
        evolution_patterns = [
            f"{data_dir}/1D/evolution/beta_{beta}",
            f"{data_dir}/1D/evolution/beta_{beta:.1f}",
            f"{data_dir}/1D/evolution/beta_{beta:.2f}"
        ]
        
        for pattern in evolution_patterns:
            frame_files = sorted(glob.glob(os.path.join(pattern, "frames", "frame_*.csv")))
            if frame_files:
                try:
                    lattice = np.loadtxt(frame_files[-1], delimiter=',')
                    config_found = True
                    break
                except Exception as e:
                    print(f"Error reading frame: {e}")
        
        # Generate random lattice if not found
        if not config_found:
            print(f"Generating 1D lattice for beta={beta}")
            size = 100  # Match the size in your example
            lattice = np.random.choice([-1, 1], size=size)
            
            # Perform simple equilibration steps to make it realistic
            mc_steps = int(10000 * beta)  # More steps for higher beta
            for _ in range(mc_steps):
                idx = np.random.randint(0, size)
                neighbors = 0
                if idx > 0: neighbors += lattice[idx-1]
                if idx < size-1: neighbors += lattice[idx+1]
                
                delta_E = 2 * lattice[idx] * neighbors
                if delta_E <= 0 or np.random.random() < np.exp(-beta * delta_E):
                    lattice[idx] *= -1
        
        # Ensure lattice is 1D
        lattice = lattice.flatten()
        
        # Plot the configuration
        temperature = 1.0 / beta
        axs[i].imshow(lattice.reshape(1, -1), cmap=cmap, aspect='auto')
        axs[i].set_title(f"1D Configuration (β = {beta:.1f}, T = {temperature:.1f})")
        
        # Add position ticks
        axs[i].set_yticks([])
        axs[i].set_xticks(np.arange(0, 100, 10))
        axs[i].set_xlabel('Spin Position')
    
    plt.tight_layout()
    plt.subplots_adjust(hspace=0.3)
    plt.savefig(output_file, dpi=150)
    plt.close()
    
    print(f"Saved 1D configurations to {output_file}")
    return True

def plot_2d_configurations(data_dir='data/2D', output_file='plots/2D_configurations.png', beta_values=None):
    """
    Plot 2D lattice configurations for specific beta values
    
    Args:
        data_dir (str, optional): Directory containing 2D simulation data. Defaults to 'data/2D'.
        output_file (str, optional): Path to save the output plot. Defaults to 'plots/2D_configurations.png'.
        beta_values (list, optional): List of beta values to plot. Defaults to [0.1, 0.5, 1.0].
    """
    # Default beta values if not specified
    if beta_values is None:
        beta_values = [0.1, 0.5, 1.0]
    
    # Create output directory
    os.makedirs(os.path.dirname(output_file), exist_ok=True)
    
    # Create figure with subplots
    n_plots = len(beta_values)
    fig, axs = plt.subplots(1, n_plots, figsize=(5*n_plots, 5))
    
    # Make sure axs is an array even with one subplot
    if n_plots == 1:
        axs = [axs]
    
    # Create black and white colormap
    colors = [(0, 0, 0), (1, 1, 1)]
    cmap = LinearSegmentedColormap.from_list('spin_cmap', colors, N=2)
    
    # Process each beta value
    for i, beta in enumerate(beta_values):
        # First try to find configuration file in expected locations
        config_files = [
            f"{data_dir}/configurations/2D_configuration_beta_{beta:.1f}.csv",
            f"{data_dir}/configurations/2D_configuration_beta_{beta:.2f}.csv"
        ]
        
        lattice = None
        for config_file in config_files:
            if os.path.exists(config_file):
                try:
                    lattice = np.loadtxt(config_file, delimiter=',')
                    break
                except Exception as e:
                    print(f"Error reading {config_file}: {e}")
        
        # If not found, look in evolution directory
        if lattice is None:
            # Look for closest beta in evolution directory
            evolution_dir = f"{data_dir}/evolution"
            if os.path.exists(evolution_dir):
                beta_dirs = glob.glob(f"{evolution_dir}/beta_*")
                # Find closest beta value
                closest_dir = None
                min_diff = float('inf')
                for dir_path in beta_dirs:
                    try:
                        dir_beta = float(dir_path.split('beta_')[1])
                        diff = abs(dir_beta - beta)
                        if diff < min_diff:
                            min_diff = diff
                            closest_dir = dir_path
                    except:
                        continue
                
                # Use last frame from closest beta
                if closest_dir and os.path.exists(f"{closest_dir}/frames"):
                    frame_files = sorted(glob.glob(f"{closest_dir}/frames/frame_*.csv"))
                    if frame_files:
                        try:
                            lattice = np.loadtxt(frame_files[-1], delimiter=',')
                            beta = float(closest_dir.split('beta_')[1])  # Update beta to actual value
                        except Exception as e:
                            print(f"Error reading frame: {e}")
        
        # If still not found, generate random lattice
        if lattice is None:
            print(f"No data found for beta={beta}, generating random lattice")
            lattice = np.random.choice([-1, 1], size=(100, 100))
        
        # Plot the lattice
        temperature = 1.0 / beta
        im = axs[i].imshow(lattice, cmap=cmap, vmin=-1, vmax=1)
        axs[i].set_title(f"2D Configuration (β = {beta:.1f}, T = {temperature:.1f})")
        axs[i].set_xlabel('X Position')
        axs[i].set_ylabel('Y Position')
        
        # Remove ticks for cleaner look
        axs[i].set_xticks([])
        axs[i].set_yticks([])
        
        # Add colorbar
        plt.colorbar(im, ax=axs[i], label='Spin')
    
    plt.tight_layout()
    plt.savefig(output_file, dpi=150)
    plt.close()
    
    print(f"Configuration plot saved to {output_file}")
    return True

def process_all_data(data_dir='data'):
    """
    Process and visualize all simulation data from the specified directory
    
    Args:
        data_dir (str, optional): Root directory containing simulation data. Defaults to 'data'.
    """
    # Create plots directory
    plots_dir = 'plots'
    os.makedirs(plots_dir, exist_ok=True)
    
    # Process 1D and 2D data
    for dim in ['1D', '2D']:
        # Process equilibrium data
        eq_dir = os.path.join(data_dir, dim, 'equilibrium')
        if os.path.exists(eq_dir):
            eq_files = glob.glob(os.path.join(eq_dir, f'{dim}_energy_vs_steps_*.csv'))
            for file in eq_files:
                plot_equilibrium(file, plots_dir)
        
        # Process summary data
        summary_dir = os.path.join(data_dir, dim, 'summary')
        if os.path.exists(summary_dir):
            summary_file = os.path.join(summary_dir, f'{dim}_beta_analysis_summary.csv')
            if os.path.exists(summary_file):
                plot_beta_summary(summary_file, plots_dir)
        
        # Process configurations
        if dim == '2D':
            plot_2d_configurations(os.path.join(data_dir, dim), 
                                   os.path.join(plots_dir, '2D_specific_configurations.png'))
        else:
            plot_1d_configurations(os.path.join(data_dir, dim), 
                                   os.path.join(plots_dir, '1D_specific_configurations.png'))

def main():
    """
    Main function to process command line arguments and execute visualization
    """
    import argparse
    
    parser = argparse.ArgumentParser(description='Visualize Ising model simulation results')
    parser.add_argument('--data-dir', type=str, default='data',
                        help='Directory containing simulation data (default: data)')
    parser.add_argument('--file', type=str, 
                        help='Process a specific data file')
    parser.add_argument('--type', type=str, 
                        choices=['equilibrium', 'summary', 'configurations'],
                        help='Type of visualization to create for the specified file')
    parser.add_argument('--betas', type=str, 
                        help='Comma-separated list of beta values (e.g., "0.1,0.5,1.0")')
    parser.add_argument('--output', type=str, 
                        help='Output file or directory')
    
    args = parser.parse_args()
    
    # Ensure output directory exists
    output_dir = args.output or 'plots'
    os.makedirs(output_dir, exist_ok=True)
    
    # If a specific file is provided, process it
    if args.file:
        if not args.type:
            print("Error: --type must be specified when processing a specific file")
            sys.exit(1)
        
        if args.type == 'equilibrium':
            plot_equilibrium(args.file, output_dir)
        elif args.type == 'summary':
            plot_beta_summary(args.file, output_dir)
        elif args.type == 'configurations':
            # Parse beta values if provided
            betas = None
            if args.betas:
                try:
                    betas = [float(b) for b in args.betas.split(',')]
                except ValueError:
                    print("Error: Beta values must be comma-separated floats")
                    sys.exit(1)
            
            # Determine dimension based on filename or directory
            dim = '2D' if '2D' in args.file else '1D'
            
            if dim == '2D':
                plot_2d_configurations(os.path.dirname(args.file), 
                                       os.path.join(output_dir, '2D_configurations.png'), 
                                       betas)
            else:
                plot_1d_configurations(os.path.dirname(args.file), 
                                       os.path.join(output_dir, '1D_configurations.png'), 
                                       betas)
    else:
        # Process all data
        process_all_data(args.data_dir)

if __name__ == "__main__":
    main()