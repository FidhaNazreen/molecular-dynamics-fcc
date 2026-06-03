# Makefile for the Lennard-Jones FCC molecular dynamics simulation

CC      := cc
CFLAGS  := -O2 -Wall
LDLIBS  := -lm
SRC     := src/md_fcc.c
BIN     := md_fcc

# Files produced by a run (cleaned by `make clean-data`).
DATA    := cord_init.txt cord_final.txt trajectory.xyz \
           energy.txt vacf.txt top.txt rdf.txt

.PHONY: all run plots clean clean-data

all: $(BIN)

$(BIN): $(SRC)
	$(CC) $(CFLAGS) -o $(BIN) $(SRC) $(LDLIBS)

# Build (if needed) and run the simulation.
run: $(BIN)
	./$(BIN)

# Regenerate the figures from the output data using gnuplot.
plots:
	gnuplot scripts/plots.gnuplot

# Remove the compiled binary.
clean:
	rm -f $(BIN)

# Remove generated data and figures.
clean-data:
	rm -f $(DATA) *.png
