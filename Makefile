# Compiler and flags
CC = g++
CFLAGS = -Wall -std=c++17 -g

# Directories
INCLUDE_DIR = include
SRC_DIR = src
OBJ_DIR = obj
DATA_DIR = data

# Source and object files
SOURCES = $(wildcard $(SRC_DIR)/*.cpp)
OBJECTS = $(patsubst $(SRC_DIR)/%.cpp,$(OBJ_DIR)/%.o,$(SOURCES))

# Dependency files
DEPS = $(OBJECTS:.o=.d)

# Main target
TARGET = ising_model.exe

# Default rule
all: directories $(TARGET)

# Create necessary directories
directories:
	mkdir -p $(OBJ_DIR)
	mkdir -p $(DATA_DIR)/1D/equilibrium $(DATA_DIR)/1D/convergence $(DATA_DIR)/1D/summary 
	mkdir -p $(DATA_DIR)/2D/equilibrium $(DATA_DIR)/2D/convergence $(DATA_DIR)/2D/summary 

# Linking rule
$(TARGET): $(OBJECTS)
	$(CC) $(CFLAGS) -o $@ $^
	@echo "Build complete: $(TARGET)"

# Compilation rule with dependency generation
$(OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp
	$(CC) $(CFLAGS) -I$(INCLUDE_DIR) -MMD -MP -c $< -o $@

# Include generated dependency files
-include $(DEPS)

# Clean rule - removes all generated files
clean:
	rm -rf $(OBJ_DIR)/* $(TARGET)
	@echo "Clean complete"

# Rebuild rule - does a complete clean and build
rebuild: clean all

# Run the simulation
run: all
	./$(TARGET)

# Release build with optimizations
release: CFLAGS += -O3 -DNDEBUG
release: rebuild

.PHONY: all clean directories