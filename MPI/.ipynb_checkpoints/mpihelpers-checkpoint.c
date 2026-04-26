#include <mpi.h>
#include <stdlib.h>

// processor count
int P;

// this processors rank
int R;

// unique random seed for this process
// note that the rand_r function used is probably not a very robust PRNG
unsigned int SEED;

// mpi boilterplate
void mpi_on() {
    MPI_Init(NULL, NULL);
    MPI_Comm_size(MPI_COMM_WORLD, &P);
    MPI_Comm_rank(MPI_COMM_WORLD, &R);

    SEED = R*R; // there may be a "more random" way to do this
}

void mpi_off() {
    MPI_Finalize();
}

// random integer in [0, max)
int rand_idx(int max) {
    return rand_r(&SEED) % max;
}

// random double in [0, 1]
double rand_roll() {
    return rand_r(&SEED) / (double)RAND_MAX;
}