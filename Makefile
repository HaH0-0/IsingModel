CC = g++
CFLAGS = -std=c++11 -O2 -Wall
SRC = main.cpp monte_carlo_simulator.cpp particle.cpp ising_model.cpp
EXEC = run.exe


all: 
	$(CC) $(CFLAGS) $(SRC) -o $(EXEC)

clean:
	rm -f $(EXEC)