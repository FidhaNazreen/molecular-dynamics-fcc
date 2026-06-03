# Molecular Dynamics of a Lennard-Jones FCC Lattice

![Language](https://img.shields.io/badge/language-C-blue.svg)
![Build](https://img.shields.io/badge/build-make-success.svg)
![License](https://img.shields.io/badge/license-MIT-green.svg)
![Domain](https://img.shields.io/badge/domain-Molecular%20Dynamics-purple.svg)

A from-scratch **molecular dynamics (MD)** engine in C that simulates **256 particles**
initialized on a **face-centered-cubic (FCC) lattice** and evolved under the
**Lennard-Jones potential** using the **Velocity Verlet** integrator.

The code measures the full set of standard observables — energies, the translational
order parameter, the radial distribution function, and the velocity autocorrelation
function — entirely from first principles, with no external simulation libraries.

> Developed as **Project 1** for **BME 483** by **Fidha Nazreen Kunnath Muhammedkutty**.
> The original project report (with result figures) is in [`docs/BME483-Project1.pdf`](docs/BME483-Project1.pdf).

---

## Physics

All quantities are expressed in **reduced (Lennard-Jones) units** — mass $m = 1$,
energy $\epsilon = 1$, and $k_B T = 1$.

### Velocity Verlet integration

The equations of motion are integrated with the time-reversible Velocity Verlet scheme
(shown for $x$; identical for $y$ and $z$):

$$x(t + \Delta t) = x(t) + v_x(t)\,\Delta t + \tfrac{1}{2} a_x(t)\,\Delta t^2$$

$$v_x(t + \Delta t) = v_x(t) + \frac{a_x(t) + a_x(t + \Delta t)}{2}\,\Delta t$$

### Lennard-Jones potential

Particles interact through the pairwise Lennard-Jones potential, evaluated within a
spherical cutoff $r_c$:

$$U_{LJ} = 4\epsilon \sum_{i,j} \left[ \left(\frac{\sigma}{r_{ij}}\right)^{12} - \left(\frac{\sigma}{r_{ij}}\right)^{6} \right]$$

The acceleration on each particle follows from $a_x = -\partial U / \partial x$:

$$a_x = 48\epsilon \sum_{i,j} \left[ \left(\frac{1}{r_{ij}}\right)\left(\frac{\sigma}{r_{ij}}\right)^{12} - 0.5\left(\frac{1}{r_{ij}}\right)\left(\frac{\sigma}{r_{ij}}\right)^{6} \right](x_i - x_j)$$

### Initial conditions

- **Positions:** 256 particles placed on an FCC lattice ($4 \times 4^3$ unit cells)
  at reduced density $\rho = 0.8$.
- **Momenta:** drawn from the Maxwell-Boltzmann distribution corresponding to $k_B T = 1$.

### Boundary conditions

Periodic boundary conditions with the **minimum-image convention** are applied in all
three dimensions, so the central box behaves as an infinite bulk system.

---

## Simulation parameters

| Parameter | Symbol | Value |
|-----------|--------|-------|
| Number of particles | $N$ | 256 |
| Reduced density | $\rho$ | 0.8 |
| Temperature | $k_B T$ | 1.0 |
| Time step | $\Delta t$ | 0.01 |
| Initial / final time | $t_0, t_f$ | 0 / 1000 |
| Total steps | — | 100,000 |
| LJ cutoff | $r_c$ | $a_\text{cell}$ |
| LJ length scale | $\sigma$ | $a_\text{cell} / 4$ |
| LJ energy scale | $\epsilon$ | 1.0 |

where $a_\text{cell} = (4/\rho)^{1/3}$ is the FCC lattice constant.

---

## Observables

| Observable | Output file | Description |
|------------|-------------|-------------|
| Kinetic / potential / total energy | `energy.txt` | Columns: `time  U  K  E` (per particle) |
| Translational order parameter $\rho(k,t)$ | `top.txt` | $\frac{1}{N}\sum_i \cos(\mathbf{k}\cdot\mathbf{r}_i)$, melting indicator |
| Radial distribution function $g(r)$ | `rdf.txt` | Pair correlation of the final frame |
| Velocity autocorrelation $C_{vv}(t)$ | `vacf.txt` | $\langle \mathbf{p}(t_0)\cdot\mathbf{p}(t)\rangle / 3N$, origin at $t_0 = 100$ |
| Trajectory | `trajectory.xyz` | XYZ snapshots every 10 steps (VMD / OVITO) |
| Initial / final coordinates | `cord_init.txt`, `cord_final.txt` | Configuration dumps |

---

## Build & run

**Requirements:** a C compiler (`cc`/`gcc`/`clang`), `make`, and optionally `gnuplot`
for the figures.

```bash
# Compile
make

# Run the simulation (writes the output files listed above)
make run

# Regenerate the figures from the data (requires gnuplot)
make plots
```

Or without `make`:

```bash
cc -O2 -o md_fcc src/md_fcc.c -lm
./md_fcc
```

---

## Results

The simulation reproduces the expected physics of a Lennard-Jones solid/liquid
(see [`docs/BME483-Project1.pdf`](docs/BME483-Project1.pdf) for the original figures):

- **Energy conservation** — after a short relaxation, the total energy fluctuates around
  a stable plateau, while kinetic and potential energy equilibrate near $K \approx 1.5$
  and $U \approx -2.7$ per particle.
- **Translational order parameter** oscillates between roughly $\pm 0.05$, consistent
  with the $\mathcal{O}(N^{-1/2}) = 0.0625$ amplitude expected for a disordered (melted)
  configuration.
- **Radial distribution function** peaks near $r \gtrsim L/2$, showing the dominant
  neighbor shell of the final configuration.
- **Velocity autocorrelation** computed from an equilibrated time origin ($t_0 = 100$)
  shows the characteristic rapid initial decay before leveling off.

---

## Project structure

```
.
├── src/
│   └── md_fcc.c              # The full MD engine (heavily commented)
├── scripts/
│   └── plots.gnuplot         # Regenerates all figures from the output data
├── docs/
│   └── BME483-Project1.pdf   # Original project report with result figures
├── Makefile                  # build / run / plot / clean targets
├── LICENSE                   # MIT
└── README.md
```

---

## License

Released under the [MIT License](LICENSE).
