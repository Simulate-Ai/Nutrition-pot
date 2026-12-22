CXX ?= g++
CXXFLAGS ?= -O3 -march=native -fopenmp -funroll-loops -std=c++17 -Wall -Wextra -Wno-unused-parameter
all: fslbm
fslbm: fslbm.cpp geom_sdf.cpp
	$(CXX) $(CXXFLAGS) -o $@ fslbm.cpp
geom: geom_sdf.cpp
	$(CXX) -O3 -march=native -fopenmp -shared -fPIC -o libgeom.so geom_sdf.cpp
clean:
	rm -f fslbm libgeom.so
