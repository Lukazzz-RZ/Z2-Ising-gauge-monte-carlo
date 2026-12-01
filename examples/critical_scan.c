/* Independent-chain energy scans with sweeps defined as 3 L^3 proposals. */
#include "ising_gauge.h"
#include <errno.h>
static void sweep(void) {
    for(long i=0;i<3L*L*L*L;++i) metropolis();
}
int main(int argc,char **argv){
    if(argc!=4){fprintf(stderr,"Usage: %s beta seed hot|cold\n",argv[0]);return EXIT_FAILURE;}
    char *end;
    beta=strtod(argv[1],&end);
    if(end==argv[1]||*end||!isfinite(beta)||beta<=0) return EXIT_FAILURE;
    errno=0;
    long seed=strtol(argv[2],&end,10);
    if(end==argv[2]||*end||errno||seed<1||seed>2147483647L) return EXIT_FAILURE;
    Ini_N_Rand((int)seed);
    precalc_exp(probs); precalc_offset(off_p,off_n);
    if(!strcmp(argv[3],"hot")) ini_Matriz_rand();
    else if(!strcmp(argv[3],"cold")) ini_Matriz_const(1);
    else return EXIT_FAILURE;
    const double volume=(double)L*L*L;
    puts("L,beta,seed,start,sweep,plaquette");
    for(int i=1;i<=640;++i){
        sweep();
        if(i>128 && (i-128)%2==0){
            double p=-(double)H()/(3.*volume);
            if(!isfinite(p)||fabs(p)>1.) return EXIT_FAILURE;
            printf("%d,%.8g,%ld,%s,%d,%.12g\n",L,beta,seed,argv[3],i,p);
        }
    }
    return EXIT_SUCCESS;
}
