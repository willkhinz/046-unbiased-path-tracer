CXX ?= clang++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -Wno-unused-parameter
SRC := $(wildcard src/*.cpp)

ptrace: $(SRC) $(wildcard src/*.hpp)
	$(CXX) $(CXXFLAGS) -o $@ $(SRC) -pthread

clean:
	rm -f ptrace

.PHONY: clean
