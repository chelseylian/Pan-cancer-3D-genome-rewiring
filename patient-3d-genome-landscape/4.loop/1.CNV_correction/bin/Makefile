CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra

all: allvalidpairs_to_coverage

allvalidpairs_to_coverage: allvalidpairs_to_coverage.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	$(RM) allvalidpairs_to_coverage

.PHONY: all clean

