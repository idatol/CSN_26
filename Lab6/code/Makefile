# Build and run the simulator from the code/ folder:
#   make          -> compiles ./simulate
#   make run      -> runs all three variants with the default parameters
CXX = g++
CXXFLAGS = -std=c++17 -O2 -Wall -Wextra

simulate: simulate.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

run: simulate
	mkdir -p ../data
	./simulate BA
	./simulate RandomAttachment
	./simulate NoGrowth

clean:
	rm -f simulate

.PHONY: run clean
