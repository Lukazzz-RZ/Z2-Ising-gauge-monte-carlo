#pragma once
#define _CRT_SECURE_NO_WARNINGS
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <direct.h>
#define MAKE_DIR(path) _mkdir(path)
#else
#include <sys/stat.h>
#define MAKE_DIR(path) mkdir(path, 0777)
#endif 
#include <time.h>

#define NormRANu ((1.0 / 4294967296.0))
#define L 24
#define N_BLOCKS 100

typedef struct {
    int x;
    int y;
    int z;
} Nodo;

/// Paris y Rapuano
extern unsigned int irr[256];
extern unsigned int ir1;
extern unsigned char ind_ran, ig1, ig2, ig3;


/// Variables globales del modelo
extern double beta;                     // Inversa de la temperatura
extern int MC_STEPS;                    // Número de pasos de Monte Carlo
extern int MAX_TERM_ATTP; 			    // Número máximo de intentos de termalización
extern Nodo Matriz[L][L][L];            // Matriz que contiene los nodos del sistema
extern double probs[5];            // Array para almacenar los valores precalculados de exp(-beta*dE)
extern int off_p[L];                    // Array para almacenar los offsets periódicos positivos
extern int off_n[L];                    // Array para almacenar los offsets periódicos negativos



double N_Rand(void);                    
void Ini_N_Rand(int SEMILLA);
void Mat_bin(int n);
int get_link(int x, int y, int z, int dir);

void precalc_exp(double* probs);
void precalc_offset(int* off_p, int* off_n);
void ini_Matriz_rand();
void ini_Matriz_const(int val);

int metropolis();
void termalize(double cond, int term_steps, int saveMat);
void overrelax();

long int H(void);
int Loops(int n, int x, int y, int z, int d);
void LoopsHastaNmax(int nMin, int nMax, int* ELoops, int x, int y, int z, int d);
int calc_deltaE(int x, int y, int z, int d);
