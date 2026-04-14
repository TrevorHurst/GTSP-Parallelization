#include <mpi.h>
#include <stdio.h>
#include <math.h>
#include "genetics.c"

// settings for exchange
const int EXCHANGE_INTERVAL = 250; // processors exchange their best chromosones after this many generations
const int SHARE_COUNT = 2; // each core shares this many of its best chromosomes
const int IMPATIENCE_MAX = 16; // after this many exchanges with no progress, end the algorithm
const int CATACLYSM_INTERVAL = 4; // after this many exchanges with no progress, trigger a cataclysm
const int MAX_GENS = 10000;

int TOURN_SIZE = 3; // the size of the tournaments for selection

void write_solution(gene* chrom, float fitness);

//main
int main(int argc, char* argv[]) {

    mpi_on();
    read_graph();

    if (R == 0) printf("Cluster count: %d\nNodes per cluster: %d\n", CLUSTER_COUNT, NODES_PER_CLUSTER);

    
    double t = MPI_Wtime();

    
    // the size of a chromosome in bytes
    size_t CHROM_SIZE = CLUSTER_COUNT * sizeof(gene);

    // two buffers for parents and children.
    gene* bufferA = malloc(POP_SIZE * CHROM_SIZE);
    gene* bufferB = malloc(POP_SIZE * CHROM_SIZE);

    // buffers for fitness, ranks, and results of selection
    float* fitness = malloc(POP_SIZE * sizeof(float)); // maps pop idx -> fitness
    int* ranks = malloc(POP_SIZE * sizeof(int)); // maps rank -> pop idx
    int* selected = malloc(POP_SIZE * sizeof(int)); // contains ranks of selected chromoosomes

    // i used raw byte buffers to send chromosomes alongside the best local solution so far
    size_t send_size = SHARE_COUNT * CHROM_SIZE + sizeof(float);
    void* send_buf = malloc(send_size);
    void* recv_buf = malloc(send_size * P);

    // addresses used for swapping buffers
    gene* temp_addr;
    gene* parents = bufferA;
    gene* children = bufferB;

    // initialize ranks
    // we have to do this since the ranking process is a sort, not a write, 
    for (int i = 0; i < POP_SIZE; i++) {
        ranks[i] = i;
    }


    int impatience = 0; // counts how many exchanges without a global improvement
    float mean = 0; // mean of fitnesses
    float global_best = INFINITY; // global best so far, updated every exchange

    initialize_pop(parents);
    get_fitness(parents, fitness, &mean);
    rank(fitness, ranks);

    for (int gen = 0; gen <= MAX_GENS; gen++) {

        float best = fitness[ranks[0]];


        if (R == 0 && gen % 100 == 0) {
            printf("Gen: %d | Best: %.2f | Mean: %.2f\n", gen, best, mean);
            //print_chrom(&parents[ranks[0]]);
        }

        // tournament selection
        tournament_select(ranks, selected, TOURN_SIZE);

        // for every pair of selected parents, create two children and mutate them
        for (int i = 0; i < POP_SIZE; i += 2) {

            int par_a_idx = selected[i] * CLUSTER_COUNT;
            int par_b_idx = selected[i+1] * CLUSTER_COUNT;

            int chi_a_idx = i * CLUSTER_COUNT;
            int chi_b_idx = (i+1) * CLUSTER_COUNT;

            crossover(&parents[par_a_idx], &parents[par_b_idx], &children[chi_a_idx]);
            crossover(&parents[par_b_idx], &parents[par_a_idx], &children[chi_b_idx]);
            mutate(&children[chi_a_idx]);
            mutate(&children[chi_b_idx]);
        }

        // EXCHANGE
        if (gen > 0 && gen % EXCHANGE_INTERVAL == 0) {
            
            // copy send data into buffer; includes SHARE_COUNT chromosomes plus a local best fitness
            char *p = (char*)send_buf;
            for (int r = 0; r < SHARE_COUNT; r++) {
                int src_idx = ranks[r] * CLUSTER_COUNT;
                memcpy(p, &parents[src_idx], CHROM_SIZE);
                p += CHROM_SIZE;
            }

            // copy local best fitness into the buffer
            memcpy(p, &best, sizeof(float));

            // gather
            MPI_Allgather(
                send_buf, (int)send_size, MPI_BYTE, 
                recv_buf, (int)send_size, MPI_BYTE,
                MPI_COMM_WORLD
            );

            // read recv_buffer
            float best_loc_best = INFINITY;
            for (int p = 0; p < P; p++) {
                char* slice = (char*)recv_buf + p*send_size;
                gene* chrom = (gene*)slice;
                float* loc_best = (float*)(slice+CHROM_SIZE);

                int dest = p * SHARE_COUNT * CLUSTER_COUNT;

                memcpy(&children[dest], chrom, CHROM_SIZE);
                if (*loc_best < best_loc_best) best_loc_best = *loc_best;
            }

            
            int global_progress = best_loc_best < global_best;

            //printf("%d\n", global_progress);

            // check impatience
            if (global_progress) {
                impatience = 0;
                global_best = best_loc_best;
            }
            else {
                impatience++;
                //if (R == 0) printf("Impatience: %d\n", impatience);
                if (impatience == IMPATIENCE_MAX) break;
                else if (impatience % CATACLYSM_INTERVAL == 0) {
                    if (R == 0) printf("Cataclysm!\n");
                    cataclysm(parents, ranks);
                    get_fitness(parents, fitness, &mean);
                    rank(fitness, ranks);
                }
            }


        }
        else { // if we don't do a global exchange of elites, preserve the local elites
            for (int i = 0; i < ELITISM; i++) {
                int idx = ranks[i] * CLUSTER_COUNT;
                for (int j = 0; j < CLUSTER_COUNT; j++) {
                    children[i * CLUSTER_COUNT + j] = parents[idx + j];
                }
            }
        }

        // swap parent and child buffers
        temp_addr = parents;
        parents = children;
        children = temp_addr;

        // prepare the fitness/ranks of the new generation
        get_fitness(parents, fitness, &mean);
        rank(fitness, ranks);

    }

    t = MPI_Wtime() - t;

    if (R == 0) printf("Closest: %.2f\nElapsed time: %lf\n", fitness[ranks[0]], t);

    write_solution(&parents[ranks[0] * CLUSTER_COUNT], fitness[ranks[0]]);
    

    free(parents);
    free(children);
    free(fitness);
    free(ranks);
    free(selected);
    free(send_buf);
    free(recv_buf);

    free_graph();
    mpi_off();
}

void write_solution(gene* chrom, float fitness) {
    FILE* f = fopen(CHROM_FILENAME, "w+");

    fprintf(f, "%f\n", fitness);
    for (int i = 0; i < CLUSTER_COUNT-1; i++) {
        fprintf(f, "%d,", chrom[i].c);
    }
    fprintf(f, "%d\n", chrom[CLUSTER_COUNT-1].c);

    for (int i = 0; i < CLUSTER_COUNT-1; i++) {
        fprintf(f, "%d,", chrom[i].n);
    }
    fprintf(f, "%d\n", chrom[CLUSTER_COUNT-1].n);

    fclose(f);
}