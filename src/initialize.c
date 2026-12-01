#include "../include/ising_gauge.h"

// INITIALIZATION AND PRECOMPUTATION


//Initialize global variables
Nodo Matriz[L][L][L];
double beta = 0.8;        // Inverse temperature
int MAX_TERM_ATTP = 100000;  // Maximum thermalization attempts
double probs[5];      // Precomputed values of exp(-beta*dE)
int off_p[L];              // Positive periodic offsets
int off_n[L];              // Negative periodic offsets


// Precompute exp(-beta*dE) for dE = -8, -4, 0, 4, 8
void precalc_exp(double* probs) {
    for (int i = 0; i < 5; i++) {
        probs[i] = exp(-beta * (-8 + 4 * i));
    }
    return;
}

// Precompute periodic offsets for a lattice of size L
void precalc_offset(int* off_p, int* off_n) {
    for (int i = 0; i < L - 1; i++) {
        off_p[i] = 1;
        off_n[i + 1] = -1;
    }
    off_p[L - 1] = -(L - 1);
    off_n[0] = (L - 1);
    return;
}

// Assign random values (+1 or -1) to all lattice links
void ini_Matriz_rand() {
    for (int i = 0; i < L; i++) {
        for (int j = 0; j < L; j++) {
            for (int k = 0; k < L; k++) {
                Matriz[i][j][k].x = 2 * ((int)(N_Rand() + 0.5)) - 1;
                Matriz[i][j][k].y = 2 * ((int)(N_Rand() + 0.5)) - 1;
                Matriz[i][j][k].z = 2 * ((int)(N_Rand() + 0.5)) - 1;
            }
        }
    }
}

void ini_Matriz_const(int val) {
    if (val != 1 && val != -1) {
        printf("Error: ini_Matriz_const accepts only 1 or -1\n");
        return;
    }

    for (int i = 0; i < L; i++) {
        for (int j = 0; j < L; j++) {
            for (int k = 0; k < L; k++) {
                Matriz[i][j][k].x = val;
                Matriz[i][j][k].y = val;
                Matriz[i][j][k].z = val;
            }
        }
    }
}