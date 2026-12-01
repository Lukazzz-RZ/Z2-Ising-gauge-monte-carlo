#include "ising_gauge.h"
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "Check failed: %s (line %d)\n", #c, __LINE__); return 1; } } while (0)
int main(void) {
    Ini_N_Rand(12345);
    precalc_offset(off_p, off_n);
    precalc_exp(probs);
    ini_Matriz_const(1);
    CHECK(H() == -3L * L * L * L);
    for (int d=0; d<3; ++d) CHECK(Loops(3, L-1, L-1, L-1, d) == 1);
    ini_Matriz_rand();
    int sites[] = {0, 1, L-1};
    for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) for (int k=0; k<3; ++k)
    for (int d=0; d<3; ++d) {
        int x=sites[i], y=sites[j], z=sites[k];
        int *link = d==0 ? &Matriz[x][y][z].x : d==1 ? &Matriz[x][y][z].y : &Matriz[x][y][z].z;
        long before=H();
        int predicted=calc_deltaE(x,y,z,d);
        *link *= -1;
        CHECK(H()-before == predicted);
        *link *= -1;
    }
    for (int i=0; i<50; ++i) {
        long before=H();
        int delta=metropolis();
        CHECK(H()-before == delta);
    }
    long before=H();
    overrelax();
    CHECK(H() == before);
    return 0;
}
