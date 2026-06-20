# Makefile for CUDA project

# Compiler
NVCC = nvcc

# Executable name
TARGET = main

# Source files
SRC = main.c  kernel.cu cpufn.c

# Compiler flags
NVCCFLAGS = -O3

# Architecture flags 
ARCH = -arch=sm_70 # (e.g., sm_35, sm_50, sm_61, etc.)

# Build rule
all: $(TARGET)

$(TARGET): $(SRC)
	$(NVCC) -x cu $(ARCH) $(NVCCFLAGS) -o $(TARGET) $(SRC)

# Clean rule
clean:
	rm -f $(TARGET) *.txt

.PHONY: all clean  # .PHONY indicates that all and clean are not actual files, but commands.

