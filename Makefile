# strict IEEE arithmetic: no -ffast-math, no -march=native, no FMA contraction, so results do not depend on the processor
OPT = -O3 -Wall -Wextra -Wno-misleading-indentation -Wno-parentheses -ffp-contract=off -fno-trapping-math -fno-math-errno
CFLAGS = -std=gnu11 $(OPT) -fcx-limited-range -DVERSION='"$(shell git describe --always --dirty 2>/dev/null || echo 1.0)"'
CXXFLAGS = -std=c++17 $(OPT)
LDLIBS = -lgsl -lgslcblas -lm
# make HIGGSTOOLS=<installation prefix>; without it "zee scan" is not available and the HiggsTools columns of "zee eval" stay empty
ifdef HIGGSTOOLS
CXXFLAGS += -DHIGGSTOOLS -isystem $(HIGGSTOOLS)/include
HTLIB = $(firstword $(wildcard $(HIGGSTOOLS)/lib/libHiggsTools.* $(HIGGSTOOLS)/lib64/libHiggsTools.*))
LDLIBS += $(HTLIB) -Wl,-rpath,$(abspath $(dir $(HTLIB)))
endif
OBJ = $(patsubst src/%.c,build/%.o,$(wildcard src/*.c)) build/higgstools.o
zee: $(OBJ)
	$(CXX) $(OBJ) -o $@ $(LDLIBS)
build/%.o: src/%.c src/zee.h src/consistency_scale.h src/higgstools.h | build
	$(CC) $(CFLAGS) -c $< -o $@
build/scan.o: $(wildcard .git/logs/HEAD) # the code version is written to every chunk
build/higgstools.o: src/higgstools.cpp src/higgstools.h | build
	$(CXX) $(CXXFLAGS) -c $< -o $@
build:
	mkdir -p $@
clean:
	rm -rf zee build
.PHONY: clean
