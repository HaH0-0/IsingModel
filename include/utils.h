#ifndef UTILS_H
#define UTILS_H

#include <string>
#include <vector>
#include <filesystem>

/**
 * Utility functions for the Ising model simulation
 */
namespace IsingUtils {
    // File system utilities
    bool createDirectory(const std::string& path);
    
    // Statistical utilities
    double calculateMean(const std::vector<double>& values);
    double calculateVariance(const std::vector<double>& values);
    double calculateStandardError(const std::vector<double>& values);
    
    // String formatting
    std::string formatDouble(double value, int precision = 6);
    std::string formatWithLeadingZeros(int value, int width);
}

#endif 