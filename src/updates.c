#include "../include/ising_gauge.h"

// MONTE CARLO UPDATES

// Flip the link in the specified direction
static inline void flip_link(int x, int y, int z, int dir) { // Inline for efficiency
    if (dir == 0) Matriz[x][y][z].x *= -1;
    if (dir == 1) Matriz[x][y][z].y *= -1;
    if (dir == 2) Matriz[x][y][z].z *= -1;
}

// Compute dE for the specified link
int calc_deltaE(int x, int y, int z, int d) {
    int DeltaE = 0;

    if (d == 0) {
        DeltaE = 2 * (Loops(1, x, y, z, 0) + Loops(1, x, y, z, 1) +
            Loops(1, x, y, z + off_n[z], 0) + Loops(1, x, y + off_n[y], z, 1));
    }
    if (d == 1) {
        DeltaE = 2 * (Loops(1, x, y, z, 1) + Loops(1, x, y, z, 2) +
            Loops(1, x + +off_n[x], y, z, 1) + Loops(1, x, y, z + off_n[z], 2));
    }
    if (d == 2) {
        DeltaE = 2 * (Loops(1, x, y, z, 2) + Loops(1, x, y, z, 0) +
            Loops(1, x + +off_n[x], y, z, 0) + Loops(1, x, y + off_n[y], z , 2));
    }

    return DeltaE;
}

// One Metropolis step
int metropolis() {
    int n_x = (int)(L * N_Rand());
    int n_y = (int)(L * N_Rand());
    int n_z = (int)(L * N_Rand());
    int n_dir = (int)(3 * N_Rand());
    //printf("n_x: %d ,n_y: %d ,n_z: %d , dir: %d\t", n_x, n_y, n_z, n_dir);
    // Compute dE
    int Delta_E = calc_deltaE(n_x, n_y, n_z, n_dir);

    // Map to the range [0..4]
    int ind = Delta_E / 4 + 2;

    double r = N_Rand();
	//printf("r=%.5f, prob=%.5f, dE = %d\n", r, probs[ind], Delta_E);
    // Metropolis criterion
	if (r < probs[ind]) {
        flip_link(n_x, n_y, n_z, n_dir);
		//printf("Accepted dE = %d\n", Delta_E);
        return Delta_E;
    }

	return 0; // Update rejected
}

int metropolis_con_seleccion(int n_x, int n_y, int n_z, int n_dir) {
    //printf("n_x: %d ,n_y: %d ,n_z: %d , dir: %d\t", n_x, n_y, n_z, n_dir);
    // Compute dE
    int Delta_E = calc_deltaE(n_x, n_y, n_z, n_dir);

    // Map to the range [0..4]
    int ind = Delta_E / 4 + 2;

    double r = N_Rand();
    //printf("r=%.5f, prob=%.5f, dE = %d\n", r, probs[ind], Delta_E);
    // Metropolis criterion
    if (r < probs[ind]) {
        flip_link(n_x, n_y, n_z, n_dir);
        //printf("Accepted dE = %d\n", Delta_E);
        return Delta_E;
    }

    return 0; // Update rejected
}

// Thermalize using a specified variation criterion
void termalize(double cond, int term_steps, int saveMat) {

    MAKE_DIR("Results");
    MAKE_DIR("Results/Comprobaciones");
    MAKE_DIR("Results/MatC");

    // OPEN OUTPUT FILE
    char filename_term[256];
    sprintf(filename_term, "Results/Comprobaciones/TermalizacionRed%d_beta%.2f.txt", L, beta);
    FILE* f = fopen(filename_term, "w");
    if (f == NULL) {
        printf("Could not open the thermalization file.\n");
        return;
    }

	// INICIO DE LA THERMALIZATION
	int E0 = H();   // Initial energy
    double avg_dE = cond + 1;
    int attempt = 0;

	// SAVE INITIAL VALUES
    fprintf(f, "%d\t%d\t%f\n", attempt * term_steps, E0, NAN);

	// CIRCULAR BUFFER FOR THE LAST N_BLOCKS MEAN dE VALUES
    double last_dE[N_BLOCKS] = { 0 };
    int idx = 0;

	// BUCLE DE THERMALIZATION (HASTA CONVERGENCIA)
    while (fabs(avg_dE) > cond && attempt < MAX_TERM_ATTP) {
        int dE_total = 0;

		// PERFORM term_steps METROPOLIS STEPS
        for (int step = 0; step < term_steps; step++) {
            int dE = metropolis();
            dE_total += dE;
            E0 += dE;
        }

		// AVERAGE dE OVER THE LAST term_steps STEPS (ONE BLOCK)
        double block_avg = (double)dE_total / term_steps;
        last_dE[idx % N_BLOCKS] = block_avg;
        idx++;

		// AVERAGE THE LAST N_BLOCKS BLOCKS
        int blocks_to_average = (idx < N_BLOCKS) ? idx : N_BLOCKS;
        double sum = 0;
        for (int i = 0; i < blocks_to_average; i++) sum += (last_dE[i]);
        avg_dE = sum / blocks_to_average;

		// WRITE THE BLOCK ENERGY AVERAGE TO FILE
        fprintf(f, "%d\t%d\t%.8f\n", attempt * term_steps, E0, block_avg);

		// SAVE CONFIGURATION FOR VISUALIZATION
        if (!saveMat) Mat_bin(attempt * term_steps);
        attempt++;
    }

	// COMPUTE ADDITIONAL BLOCKS AFTER CONVERGENCE FOR DIAGNOSTICS
    for (int extar = 0; extar < 50; extar++) {
        int dE_total = 0;
        for (int step = 0; step < term_steps; step++) {
            int dE = metropolis();
            dE_total += dE;
            E0 += dE;
        }
        double block_avg = (double)dE_total / term_steps;
		// SAVE VALUES TO FILE
        fprintf(f, "%d\t%d\t%.8f\n", (attempt + extar) * term_steps, E0, block_avg);
    }
    fclose(f);

	// REPORT CONVERGENCE STATUS
    if (attempt == MAX_TERM_ATTP)
        printf("Warning: thermalization has not converged\n");
    else
        printf("Thermalization completed in %d steps, mean dE/N = %.10f\n",
            attempt * term_steps, avg_dE);
}

// Transform a configuration while preserving its energy
void overrelax() {
    int dE;
    for (int x = 0; x < L; x++) {
        for (int y = 0; y < L; y++) {
            for (int z = 0; z < L; z++){
                for (int d = 0; d < 3; d++) {
                    dE = calc_deltaE(x, y, z, d);
                    if (dE == 0) flip_link(x, y, z, d);
                }
            }
        }
    }
}
