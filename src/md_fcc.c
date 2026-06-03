/*
 * ============================================================================
 *  Molecular Dynamics of a Lennard-Jones FCC Lattice
 * ----------------------------------------------------------------------------
 *  BME 483 - Project 1
 *  Author : Fidha Nazreen Kunnath Muhammedkutty (UIN: 664023252)
 *
 *  A from-scratch molecular dynamics (MD) engine that:
 *    1. Builds a face-centered-cubic (FCC) lattice of 256 particles.
 *    2. Assigns initial momenta from a Maxwell-Boltzmann distribution (kT = 1).
 *    3. Integrates the equations of motion with the Velocity Verlet algorithm.
 *    4. Uses a pairwise Lennard-Jones (LJ) potential with a spherical cutoff,
 *       the minimum-image convention, and periodic boundary conditions (PBC).
 *    5. Measures kinetic / potential / total energy, the translational order
 *       parameter, the radial distribution function g(r), and the velocity
 *       autocorrelation function (VACF).
 *
 *  All quantities are in reduced (Lennard-Jones) units:
 *    - mass      m   = 1
 *    - energy    eps = 1
 *    - kB * T        = 1
 *
 *  Build : make            (or)   cc -O2 -o md_fcc src/md_fcc.c -lm
 *  Run   : ./md_fcc        (writes the output .txt / .xyz files listed below)
 * ============================================================================
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>

#define pi (3.1415926535)

/*
 * randnorm() - draw a sample used to seed the initial momenta.
 * Returns a uniform random number in the range [-1, 1].
 */
double randnorm(void)
{
    double x = 2.0 * ((double)rand() / (double)RAND_MAX) - 1;
    return x;
}


int main() {

    /* ===================================================================== *
     *  OUTPUT FILES
     * ===================================================================== */
    FILE *cord_init  = fopen("cord_init.txt",  "w");  /* initial coordinates       */
    FILE *cord_final = fopen("cord_final.txt", "w");  /* final coordinates         */
    FILE *traj       = fopen("trajectory.xyz", "w");  /* trajectory (XYZ, VMD)     */
    FILE *energy     = fopen("energy.txt",     "w");  /* time, PE, KE, total E     */
    FILE *vacf       = fopen("vacf.txt",       "w");  /* velocity autocorrelation  */
    FILE *top        = fopen("top.txt",        "w");  /* translational order param */
    FILE *rdf        = fopen("rdf.txt",        "w");  /* radial distribution g(r)  */

    /* ===================================================================== *
     *  1. BUILD THE FCC LATTICE
     * ===================================================================== *
     *  An FCC conventional unit cell contains 4 atoms. We tile num_dir cells
     *  along each axis, giving 4 * num_dir^3 atoms in total. For 256 atoms,
     *  num_dir = 4  ->  4 * 4^3 = 256.
     */

    int num_atoms = 256;                 /* target number of particles            */
    int num_cells = num_atoms / 4;       /* number of FCC unit cells              */
    int num_dir   = cbrt(num_cells);     /* unit cells per dimension (= 4)         */

    int xnum, ynum, znum;                /* unit-cell indices along x, y, z        */

    double rho    = 0.8;                 /* reduced number density rho = N/V       */
    double a_cell = cbrt(4.0 / rho);     /* FCC lattice constant (4 atoms / cell)  */

    double L  = num_dir * a_cell;        /* simulation box length                  */
    double hl = L / 2.0;                 /* half box length (used for PBC)         */

    /* Coordinate arrays (oversized so all 4 FCC sublattices fit comfortably). */
    double x_cord_init[num_atoms * 2];
    double y_cord_init[num_atoms * 2];
    double z_cord_init[num_atoms * 2];

    /*
     * The 4-atom FCC basis (in units of a_cell):
     *     (0,0,0), (0, 1/2, 1/2), (1/2, 0, 1/2), (1/2, 1/2, 0)
     * We generate one sublattice at a time and center the box on the origin
     * by subtracting hl, so coordinates live in [-L/2, +L/2).
     */
    int count = 0;

    /* Sublattice 1: corner atoms (0, 0, 0) */
    for (xnum = 0; xnum < num_dir; xnum++) {
        for (ynum = 0; ynum < num_dir; ynum++) {
            for (znum = 0; znum < num_dir; znum++) {
                x_cord_init[count] = xnum * a_cell - hl;
                y_cord_init[count] = ynum * a_cell - hl;
                z_cord_init[count] = znum * a_cell - hl;
                count++;
            }
        }
    }

    /* Sublattice 2: face center (0, 1/2, 1/2) */
    for (xnum = 0; xnum < num_dir; xnum++) {
        for (ynum = 0; ynum < num_dir; ynum++) {
            for (znum = 0; znum < num_dir; znum++) {
                x_cord_init[count] =               xnum * a_cell - hl;
                y_cord_init[count] = a_cell / 2.0 + ynum * a_cell - hl;
                z_cord_init[count] = a_cell / 2.0 + znum * a_cell - hl;
                count++;
            }
        }
    }

    /* Sublattice 3: face center (1/2, 0, 1/2) */
    for (xnum = 0; xnum < num_dir; xnum++) {
        for (ynum = 0; ynum < num_dir; ynum++) {
            for (znum = 0; znum < num_dir; znum++) {
                x_cord_init[count] = a_cell / 2.0 + xnum * a_cell - hl;
                y_cord_init[count] =               ynum * a_cell - hl;
                z_cord_init[count] = a_cell / 2.0 + znum * a_cell - hl;
                count++;
            }
        }
    }

    /* Sublattice 4: face center (1/2, 1/2, 0) */
    for (xnum = 0; xnum < num_dir; xnum++) {
        for (ynum = 0; ynum < num_dir; ynum++) {
            for (znum = 0; znum < num_dir; znum++) {
                x_cord_init[count] = a_cell / 2.0 + xnum * a_cell - hl;
                y_cord_init[count] = a_cell / 2.0 + ynum * a_cell - hl;
                z_cord_init[count] =               znum * a_cell - hl;
                count++;
            }
        }
    }
    /* count == 256 here */

    /* Save the initial configuration. */
    for (int i = 0; i < count; i++) {
        fprintf(cord_init, "%f \t %f \t %f \n",
                x_cord_init[i], y_cord_init[i], z_cord_init[i]);
    }

    /*
     * Reciprocal-lattice wavevector k for each particle, used later for the
     * translational order parameter rho(k, t) = <cos(k . r)>.
     */
    double kx[count];
    double ky[count];
    double kz[count];
    for (int i = 0; i < count; i++) {
        kx[i] = 2.0 * pi * x_cord_init[i] / a_cell;
        ky[i] = 2.0 * pi * y_cord_init[i] / a_cell;
        kz[i] = 2.0 * pi * z_cord_init[i] / a_cell;
    }

    /* ===================================================================== *
     *  2. INITIAL MOMENTA  (Maxwell-Boltzmann distribution, kT = 1)
     * ===================================================================== *
     *  Masses are taken to be 1, so momentum == velocity throughout.
     */
    double kt = 1.0;                     /* kB * T                                 */

    double px_init[count], py_init[count], pz_init[count];   /* momenta            */
    double p0x[count],     p0y[count],     p0z[count];        /* momenta at VACF t0 */

    for (int i = 0; i < count; i++) {
        px_init[i] = sqrt(1.0 / (2.0 * kt)) * exp(-(pow(randnorm(), 2) / (2.0 * kt)));
        py_init[i] = sqrt(1.0 / (2.0 * kt)) * exp(-(pow(randnorm(), 2) / (2.0 * kt)));
        pz_init[i] = sqrt(1.0 / (2.0 * kt)) * exp(-(pow(randnorm(), 2) / (2.0 * kt)));
    }

    /* ===================================================================== *
     *  3. SIMULATION / POTENTIAL PARAMETERS
     * ===================================================================== */
    int    t0   = 0;                     /* initial time                           */
    int    tf   = 1000;                  /* final time                             */
    double dt   = 0.01;                  /* integration time step                  */
    double n0   = (tf - t0) / dt;        /* number of steps (real)                 */
    int    nnum = floor(n0);             /* number of steps (integer) -> 100000    */

    double rc      = a_cell;             /* LJ cutoff radius                       */
    double sigma   = a_cell / 4.0;       /* LJ length scale                        */
    double epsilon = 1.0;                /* LJ energy scale                        */

    /* Work arrays for positions, velocities and accelerations. */
    double x[count],  y[count],  z[count];
    double vx[count], vy[count], vz[count];
    double ax_init[count], ay_init[count], az_init[count];   /* a(t)               */
    double ax[count],      ay[count],      az[count];         /* a(t + dt)          */

    /* --------------------------------------------------------------------- *
     *  Initial acceleration a(0) from the LJ force on each particle.
     *  Force:  F = 48*eps * [ (sigma/r)^12 - 0.5*(sigma/r)^6 ] / r
     * --------------------------------------------------------------------- */
    for (int i = 0; i < count; i++) {
        double sumx = 0.0, sumy = 0.0, sumz = 0.0, rij;

        for (int j = 0; j < count; j++) {
            if (i != j) {
                double dx = x_cord_init[i] - x_cord_init[j];
                double dy = y_cord_init[i] - y_cord_init[j];
                double dz = z_cord_init[i] - z_cord_init[j];

                /* Minimum-image convention: pick the nearest periodic copy. */
                if (dx >=  hl) dx -= L;
                if (dx <  -hl) dx += L;
                if (dy >=  hl) dy -= L;
                if (dy <  -hl) dy += L;
                if (dz >=  hl) dz -= L;
                if (dz <  -hl) dz += L;

                rij = sqrt(dx*dx + dy*dy + dz*dz);

                if (rij <= rc) {
                    double r2  = rij * rij;
                    double r6  = r2 * r2 * r2;
                    double r12 = r6 * r6;
                    double f = 48.0 * epsilon *
                               (-0.5 * pow(sigma, 6) / r6 + pow(sigma, 12) / r12) / rij;
                    sumx += f * dx;
                    sumy += f * dy;
                    sumz += f * dz;
                }
            }
        }
        ax_init[i] = sumx;
        ay_init[i] = sumy;
        az_init[i] = sumz;
    }

    /* ===================================================================== *
     *  4. VELOCITY VERLET TIME INTEGRATION
     * ===================================================================== *
     *    r(t+dt) = r(t) + v(t)*dt + 0.5*a(t)*dt^2
     *    v(t+dt) = v(t) + 0.5*[a(t) + a(t+dt)]*dt
     * ===================================================================== */
    for (int k = 0; k < nnum; k++) {

        /* (a) Position update. */
        for (int i = 0; i < count; i++) {
            x[i] = x_cord_init[i] + dt*px_init[i] + (dt*dt)*ax_init[i] / 2.0;
            y[i] = y_cord_init[i] + dt*py_init[i] + (dt*dt)*ay_init[i] / 2.0;
            z[i] = z_cord_init[i] + dt*pz_init[i] + (dt*dt)*az_init[i] / 2.0;
        }

        /* (b) Wrap coordinates back into the central box (PBC). */
        for (int i = 0; i < count; i++) {
            if (x[i] >=  hl) x[i] -= L;
            if (x[i] <  -hl) x[i] += L;
            if (y[i] >=  hl) y[i] -= L;
            if (y[i] <  -hl) y[i] += L;
            if (z[i] >=  hl) z[i] -= L;
            if (z[i] <  -hl) z[i] += L;
        }

        /* (c) New accelerations a(t + dt) from the LJ force. */
        for (int i = 0; i < count; i++) {
            double sumx = 0.0, sumy = 0.0, sumz = 0.0, rij;

            for (int j = 0; j < count; j++) {
                if (i != j) {
                    double dx = x[i] - x[j];
                    double dy = y[i] - y[j];
                    double dz = z[i] - z[j];

                    if (dx >=  hl) dx -= L;
                    if (dx <  -hl) dx += L;
                    if (dy >=  hl) dy -= L;
                    if (dy <  -hl) dy += L;
                    if (dz >=  hl) dz -= L;
                    if (dz <  -hl) dz += L;

                    rij = sqrt(dx*dx + dy*dy + dz*dz);

                    if (rij <= rc) {
                        double r2  = rij * rij;
                        double r6  = r2 * r2 * r2;
                        double r12 = r6 * r6;
                        double f = 48.0 * epsilon *
                                   (-0.5 * pow(sigma, 6) / r6 + pow(sigma, 12) / r12) / rij;
                        sumx += f * dx;
                        sumy += f * dy;
                        sumz += f * dz;
                    }
                }
            }
            ax[i] = sumx;
            ay[i] = sumy;
            az[i] = sumz;
        }

        /* (d) Velocity update using the average of old and new accelerations. */
        for (int i = 0; i < count; i++) {
            vx[i] = px_init[i] + (ax_init[i] + ax[i]) * dt / 2.0;
            vy[i] = py_init[i] + (ay_init[i] + ay[i]) * dt / 2.0;
            vz[i] = pz_init[i] + (az_init[i] + az[i]) * dt / 2.0;
        }

        /* ----------------------------------------------------------------- *
         *  MEASUREMENTS
         * ----------------------------------------------------------------- */

        /* Trajectory snapshot every 10 steps (XYZ format for VMD/Ovito). */
        if (k % 10 == 0) {
            fprintf(traj, "%d \n \n", count);
            for (int i = 0; i < count; i++) {
                fprintf(traj, "A \t %f \t %f \t %f \n",
                        x_cord_init[i], y_cord_init[i], z_cord_init[i]);
            }
        }

        /* Energies: potential (LJ), kinetic, and total. */
        double pe = 0.0, ke = 0.0;
        for (int i = 0; i < count; i++) {
            double sumpe = 0.0, rij;

            for (int j = 0; j < count; j++) {
                if (i != j) {
                    double dx = x_cord_init[i] - x_cord_init[j];
                    double dy = y_cord_init[i] - y_cord_init[j];
                    double dz = z_cord_init[i] - z_cord_init[j];

                    if (dx >=  hl) dx -= L;
                    if (dx <  -hl) dx += L;
                    if (dy >=  hl) dy -= L;
                    if (dy <  -hl) dy += L;
                    if (dz >=  hl) dz -= L;
                    if (dz <  -hl) dz += L;

                    rij = sqrt(dx*dx + dy*dy + dz*dz);

                    if (rij <= rc) {
                        double r2  = rij * rij;
                        double r6  = r2 * r2 * r2;
                        double r12 = r6 * r6;
                        double U = 4.0 * epsilon *
                                   (-pow(sigma, 6) / r6 + pow(sigma, 12) / r12);
                        sumpe += U;
                    }
                }
            }
            pe += sumpe;

            /* Kinetic energy (mass = 1): 0.5 * |p|^2 */
            ke += (px_init[i]*px_init[i] +
                   py_init[i]*py_init[i] +
                   pz_init[i]*pz_init[i]) / 2.0;
        }
        fprintf(energy, "%f \t %f \t %f \t %f \n",
                dt*k, pe / (double)count, ke / (double)count,
                (pe + ke) / (double)count);

        /* Velocity autocorrelation function (VACF).
         * The time origin is taken at step 10000 (t = 100), after the system
         * has equilibrated; Cvv(t) = <p(t0) . p(t)> / 3N. */
        double sumvacf = 0.0;
        if (k == 10000) {
            for (int i = 0; i < count; i++) {
                p0x[i] = px_init[i];
                p0y[i] = py_init[i];
                p0z[i] = pz_init[i];
            }
        }
        if (k >= 10000) {
            for (int i = 0; i < count; i++) {
                sumvacf += p0x[i]*px_init[i] + p0y[i]*py_init[i] + p0z[i]*pz_init[i];
            }
            sumvacf = sumvacf / (double)(3.0 * count);
            fprintf(vacf, "%f \t %f \n", dt*k, sumvacf);
        }

        /* Translational order parameter rho(k, t) = (1/N) * sum cos(k . r). */
        double sumtop = 0.0;
        for (int i = 0; i < count; i++) {
            sumtop += cos(kx[i]*x[i] + ky[i]*y[i] + kz[i]*z[i]);
        }
        sumtop = sumtop / count;
        fprintf(top, "%f \t %f \n", dt*k, sumtop);

        /* (e) Roll state forward: current step becomes the previous step. */
        for (int i = 0; i < count; i++) {
            x_cord_init[i] = x[i];
            y_cord_init[i] = y[i];
            z_cord_init[i] = z[i];

            px_init[i] = vx[i];
            py_init[i] = vy[i];
            pz_init[i] = vz[i];

            ax_init[i] = ax[i];
            ay_init[i] = ay[i];
            az_init[i] = az[i];
        }
    }

    /* ===================================================================== *
     *  5. RADIAL DISTRIBUTION FUNCTION g(r)  (computed for the last frame)
     * ===================================================================== */
    int    nbins = 150;
    double dr    = L / (double)nbins;    /* bin width                              */
    double hist[nbins];                  /* bin edges (lower boundary of each bin) */
    int    countr[nbins];                /* pair counts per bin                    */

    for (int m = 0; m < nbins; m++) {
        hist[m]   = m * dr;
        countr[m] = 0;
    }

    /* Histogram every pair distance (minimum image) into radial shells. */
    for (int i = 0; i < count; i++) {
        double rij;
        for (int j = 0; j < count; j++) {
            if (i != j) {
                double dx = x[i] - x[j];
                double dy = y[i] - y[j];
                double dz = z[i] - z[j];

                if (dx >=  hl) dx -= L;
                if (dx <  -hl) dx += L;
                if (dy >=  hl) dy -= L;
                if (dy <  -hl) dy += L;
                if (dz >=  hl) dz -= L;
                if (dz <  -hl) dz += L;

                rij = sqrt(dx*dx + dy*dy + dz*dz);

                for (int m = 0; m < nbins; m++) {
                    if ((hist[m] <= rij) && (rij < hist[m + 1])) {
                        countr[m] += 1;
                    }
                }
            }
        }
    }

    /* Normalize each shell by its volume and the particle count. */
    for (int m = 0; m < nbins; m++) {
        double vol = 4.0 * pi *
                     (hist[m+1]*hist[m+1]*hist[m+1] - hist[m]*hist[m]*hist[m]) / 3.0;
        fprintf(rdf, "%f \t %f \n", hist[m], vol * countr[m] / (double)(count * count));
    }

    /* ===================================================================== *
     *  6. SAVE FINAL CONFIGURATION AND CLOSE FILES
     * ===================================================================== */
    for (int i = 0; i < count; i++) {
        fprintf(cord_final, "%f \t %f \t %f \n", x[i], y[i], z[i]);
    }

    fclose(cord_init);
    fclose(cord_final);
    fclose(traj);
    fclose(energy);
    fclose(top);
    fclose(rdf);
    fclose(vacf);
    return 0;
}
