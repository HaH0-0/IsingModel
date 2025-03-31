#include "utils.h"
#include <cmath>
#include <sstream>
#include <iomanip>
#include <iostream>

namespace IsingUtils {

bool createDirectory(const std::string& path) {
    try {
        if (!std::filesystem::exists(path)) {
            bool success = std::filesystem::create_directories(path);
            if (success) {
                std::cout << "Created directory: " + path << "\n";
            }
            return success;
        }
        return true;
    } catch (const std::exception& e) {
        std::cout << "Failed to create directory: " + path + " - " + e.what() << "\n";
        return false;
    }
}

double calculateMean(const std::vector<double>& values) {
    if (values.empty()) return 0.0;
    
    double sum = 0.0;
    for (double value : values) {
        sum += value;
    }
    return sum / values.size();
}

double calculateVariance(const std::vector<double>& values) {
    if (values.size() <= 1) return 0.0;
    
    double mean = calculateMean(values);
    double sum_squared_diff = 0.0;
    
    for (double value : values) {
        double diff = value - mean;
        sum_squared_diff += diff * diff;
    }
    
    // Use n-1 for sample variance
    return sum_squared_diff / (values.size() - 1);
}

double calculateStandardError(const std::vector<double>& values) {
    if (values.size() <= 1) return 0.0;
    
    double variance = calculateVariance(values);
    return std::sqrt(variance / values.size());
}

std::string formatDouble(double value, int precision) {
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(precision) << value;
    return ss.str();
}

std::string formatWithLeadingZeros(int value, int width) {
    std::ostringstream ss;
    ss << std::setw(width) << std::setfill('0') << value;
    return ss.str();
}

} 