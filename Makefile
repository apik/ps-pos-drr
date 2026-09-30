CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -Wpedantic

# Set CPPFLAGS=-I/path/include and LDFLAGS=-L/path/lib if needed.
FLINT_LIBS ?= -lflint -lmpfr -lgmp
# These extra libraries match the installed SoPlex build. For a build without
# PaPILO, omit -ltbb -lclusol; without zlib, also omit -lz.
SOPLEX_LIBS ?= -lsoplexshared -lz -ltbb -lclusol
LDLIBS ?= $(SOPLEX_LIBS) $(FLINT_LIBS)

ps-pos-drr: ps-pos-drr.cpp Makefile
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(LDFLAGS) $< -o $@ $(LDLIBS)
