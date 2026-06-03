# gnuplot script to regenerate the figures from the simulation output.
# Usage:  gnuplot scripts/plots.gnuplot   (or `make plots`)
# Produces PNG files in the current directory.

set terminal pngcairo size 900,600 enhanced font 'Helvetica,12'
set grid
set key top right

# --- Kinetic energy K(t) ---
set output 'kinetic_energy.png'
set title 'Kinetic Energy'
set xlabel 'Time'
set ylabel 'Kinetic Energy'
plot 'energy.txt' using 1:3 with lines lc rgb '#8000c0' title 'K(t)'

# --- Potential energy U(t) ---
set output 'potential_energy.png'
set title 'Potential Energy'
set ylabel 'Potential Energy'
plot 'energy.txt' using 1:2 with lines lc rgb '#8000c0' title 'U(t)'

# --- Total energy E(t) ---
set output 'total_energy.png'
set title 'Total Energy'
set ylabel 'Total Energy'
plot 'energy.txt' using 1:4 with lines lc rgb '#8000c0' title 'E(t)'

# --- Translational order parameter ---
set output 'order_parameter.png'
set title 'Translational Order Parameter'
set ylabel 'Translational order parameter'
plot 'top.txt' using 1:2 with lines lc rgb '#8000c0' title 'rho(k,t)'

# --- Radial distribution function g(r) ---
set output 'rdf.png'
set title 'Radial Distribution Function'
set xlabel 'r'
set ylabel 'g(r)'
plot 'rdf.txt' using 1:2 with lines lc rgb '#8000c0' title 'g(r)'

# --- Velocity autocorrelation function ---
set output 'vacf.png'
set title 'Velocity Autocorrelation Function'
set xlabel 'Time'
set ylabel 'C_vv(t)'
set xrange [100:200]
plot 'vacf.txt' using 1:2 with lines lc rgb '#8000c0' title 'C_vv(t)'
