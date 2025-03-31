#!/usr/bin/env python3
"""
Simplified visualization script for Ising model simulation results
"""

import os
import sys
import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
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


def plot_beta_summary(file_path, output_dir='plots'):
    """Plot summary statistics vs. beta for all simulations"""
    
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
    
    # Create figure
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10))
    
    # Plot energy vs. beta
    if 'EnergyError' in data.columns:
        ax1.errorbar(data['Beta'], data['MeanEnergy'], yerr=data['EnergyError'], 
                    fmt='ro-', capsize=4, lw=2, label='Energy')
    else:
        ax1.plot(data['Beta'], data['MeanEnergy'], 'ro-', lw=2, label='Energy')
    
    ax1.set_ylabel('Energy per site')
    ax1.set_title(f'{dim_str} Ising Model - Summary Statistics')
    ax1.grid(True)
    ax1.legend()
    
    # Plot magnetization vs. beta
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


def plot_2d_configurations(data_dir='data/2D', output_file='plots/2D_configurations.png', 
                       beta_values=None):
    """
    Plot 2D lattice configurations for specific beta values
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
        # Try to find configuration file
        config_file = f"{data_dir}/configurations/2D_configuration_beta_{beta:.1f}.csv"
        
        # If not found, try evolution directory
        if not os.path.exists(config_file):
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
                        config_file = frame_files[-1]
                        beta = float(closest_dir.split('beta_')[1])  # Update beta to actual value
        
        # If still not found, generate random lattice
        if not os.path.exists(config_file):
            print(f"No data found for beta={beta}, generating random lattice")
            lattice = np.random.choice([-1, 1], size=(100, 100))
        else:
            try:
                lattice = np.loadtxt(config_file, delimiter=',')
            except Exception as e:
                print(f"Error reading {config_file}: {e}")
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
    """Process and visualize all simulation data"""
    
    # Create plots directory
    plots_dir = 'plots'
    os.makedirs(plots_dir, exist_ok=True)
    
    # Process 1D and 2D data
    for dim in ['1D', '2D']:
        # Process summary data
        summary_dir = os.path.join(data_dir, dim, 'summary')
        if os.path.exists(summary_dir):
            summary_file = os.path.join(summary_dir, f'{dim}_beta_analysis_summary.csv')
            if os.path.exists(summary_file):
                plot_beta_summary(summary_file, plots_dir)
        
        # Process configurations
        if dim == '2D':
            # Create specific configurations plot
            plot_2d_configurations(os.path.join(data_dir, dim), os.path.join(plots_dir, '2D_specific_configurations.png'))



def main():
    """Main function to process command line arguments"""
    
    import argparse
    
    parser = argparse.ArgumentParser(description='Visualize Ising model simulation results')
    parser.add_argument('--data-dir', type=str, default='data',
                      help='Directory containing simulation data (default: data)')
    parser.add_argument('--file', type=str, help='Process a specific data file')
    parser.add_argument('--type', type=str, choices=['equilibrium', 'summary', 'animation', 'configurations'],
                      help='Type of visualization to create for the specified file')
    parser.add_argument('--frames-dir', type=str, help='Directory containing animation frames')
    parser.add_argument('--config-dir', type=str, help='Directory containing configuration files')
    parser.add_argument('--betas', type=str, help='Comma-separated list of beta values (e.g., "0.1,0.5,1.0")')
    parser.add_argument('--output', type=str, help='Output file or directory')
    
    args = parser.parse_args()
    
    # If a specific file is provided, process it
    if args.file:
        if not args.type:
            print("Error: --type must be specified when processing a specific file")
            return
        
        if not args.output:
            args.output = 'plots'
        
        if args.type == 'summary':
            plot_beta_summary(args.file, args.output)
        elif args.type == 'configurations':
            if args.betas:
                try:
                    betas = [float(b) for b in args.betas.split(',')]
                    plot_2d_configurations(args.data_dir or 'data/2D', args.output, betas)
                except Exception as e:
                    print(f"Error parsing beta values: {e}")
            else:
                print("Error: --config-dir or --betas must be specified for configurations")
    else:
        # Process all data
        process_all_data(args.data_dir)

if __name__ == "__main__":
    main()