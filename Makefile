CXX := g++
CXXFLAGS := -Wall -O2 -std=c++20 -I. -I..

primergen: main.cpp thermotable.cpp thermotable.hpp optimizer.cpp optimizer.hpp thal.cpp thal.h
	$(CXX) $(CXXFLAGS) main.cpp thermotable.cpp optimizer.cpp thal.cpp -o primergen

clean:
	rm -f primergen
