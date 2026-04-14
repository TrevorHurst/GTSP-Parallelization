#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "mpihelpers.c"
#include "graph.c"

// local population size
const int POP_SIZE = 2048;

// local elitism
const int ELITISM = 1;

// gene struct, contains cluster_id and node_id
typedef struct gene_t {
    int c;
    int n;
} gene;

// initialize the population
void initialize_pop(gene* population) {

    // used to generate random permutations of the cluster ids
    int temp;
    int* permutation = malloc(CLUSTER_COUNT * sizeof(int));

    for (int i = 0; i < CLUSTER_COUNT; i++) {
        permutation[i] = i;
    }

    for (int chrom = 0; chrom < POP_SIZE; chrom++) {
        //shuffle perm
        for (int i = CLUSTER_COUNT - 1; i > 0; i--) {
            int j = rand_idx(i+1);
            temp = permutation[i];
            permutation[i] = permutation[j];
            permutation[j] = temp;
        }

        // create the chrom
        for (int i = 0; i < CLUSTER_COUNT; i++) {
            int idx = chrom * CLUSTER_COUNT + i;
            population[idx] = (gene){permutation[i], rand_idx(NODES_PER_CLUSTER)};
        }
    }
    free(permutation);
}

// populates an array mapping pop index -> fitness, for the whole population
// also calculates mean fitness
void get_fitness(gene* population, float* fitnesses, float* mean) {
    
    // get the total sum of sequential distances, including a wrap around to the beginning
    float total = 0;
    for (int i = 0; i < POP_SIZE; i++) {
        float fitness = 0;
        for (int j = 0; j < CLUSTER_COUNT; j++) {

            int gene_idx = i * CLUSTER_COUNT + j;
            int next_gene_idx = i * CLUSTER_COUNT + ((j + 1) % CLUSTER_COUNT);
            fitness += sqrt(sqr_dist(
                population[gene_idx].c, population[gene_idx].n, 
                population[next_gene_idx].c, population[next_gene_idx].n
            ));
            
        }
        fitnesses[i] = fitness;
        total += fitness;
    }
    total /= POP_SIZE;
    *mean = total;
}

// partition step for the iterative quicksort used in rank()
int rank_partition(float* fitness, int* ranks, int lo, int hi) {
    int temp;
    int piv_ind = lo + rand_idx(hi - lo + 1);

    temp = ranks[lo];
    ranks[lo] = ranks[piv_ind];
    ranks[piv_ind] = temp;
    
    int piv = ranks[lo];
    int i = lo-1, j = hi+1;
    while (1) {
        do { i++; } while (fitness[ranks[i]] < fitness[piv]);
        do { j--; } while (fitness[ranks[j]] > fitness[piv]);
        if (i >= j) return j;

        temp = ranks[i];
        ranks[i] = ranks[j];
        ranks[j] = temp;
    }
}

// given the fitnesses array (pop index -> fitness) creates an array of ranks mapping rank -> pop index
void rank(float* fitness, int* ranks) {

    // uses an iterative quicksort
    int* stack = malloc(2 * POP_SIZE * sizeof(int));
    int top = -1;
    stack[++top] = 0;
    stack[++top] = POP_SIZE - 1;
    
    int hi, lo, p;
    while (top >= 0) {
        hi = stack[top--];
        lo = stack[top--];
        p = rank_partition(fitness, ranks, lo, hi);

        if (p > lo) {
            stack[++top] = lo;
            stack[++top] = p;
        }

        if (p + 1 < hi) {
            stack[++top] = p + 1;
            stack[++top] = hi;
        }
    }
    free(stack);
}

//given the ranks array (rank -> pop index) returns another ranks array (rank -> pop index) 
//using tournament selection with tournaments of the given size
void tournament_select(int* ranks_in, int* ranks_out, int tourn_size) {

    // each tournament selects one chromosome
    for (int i = 0; i < POP_SIZE; i++) {

        // the tournament
        // nothing is done to prevent a chromosome from winning multiple tournaments
        int best_rank = POP_SIZE;
        for (int j = 0; j < tourn_size; j++) {
            int rank = rand_idx(POP_SIZE);
            if (rank < best_rank) best_rank = rank;
        }
        ranks_out[i] = ranks_in[best_rank];
    }
}



// SCX crossover
void crossover(gene* parA, gene* parB, gene* child) {

    // tables mapping cluster id -> gene idxs in A and B
    int* clust_to_idx_A = malloc(CLUSTER_COUNT * sizeof(int));
    int* clust_to_idx_B = malloc(CLUSTER_COUNT * sizeof(int));
    int* clusts_visited = malloc(CLUSTER_COUNT * sizeof(int)); // which clusters have been visited

    for (int i = 0; i < CLUSTER_COUNT; i++) {
        clust_to_idx_A[parA[i].c] = i;
        clust_to_idx_B[parB[i].c] = i;
        clusts_visited[i] = 0;
    }

    // initial cluster
    child[0] = parA[0];
    clusts_visited[parA[0].c] = 1;
    for (int i = 1; i < CLUSTER_COUNT; i++) {

        gene prev = child[i - 1];
        gene next_A = parA[(clust_to_idx_A[prev.c] + 1) % CLUSTER_COUNT];
        gene next_B = parB[(clust_to_idx_B[prev.c] + 1) % CLUSTER_COUNT];
        gene next;

        // if both next clusters visited, add a random unvisited cluster as next
        if (clusts_visited[next_A.c] && clusts_visited[next_B.c]) {
            int c = 0;
            while (clusts_visited[c]) c++;
            next = (gene) {c, rand_idx(NODES_PER_CLUSTER)};
        }
        // if A or B visited and the other unvisited, add the unvisited cluster with its paired node as next
        else if (clusts_visited[next_A.c] && !clusts_visited[next_B.c]) next = next_B;
        else if (clusts_visited[next_B.c] && !clusts_visited[next_A.c]) next = next_A;
        else { // if A and B unvisited
            // if both are the same, add it
            if (next_A.c == next_B.c && next_A.n == next_B.n) next = next_A; 

            // otherwise choose the closest to the previous node
            else {
                double a_sqr_dist = sqr_dist(prev.c, prev.n, next_A.c, next_A.n);
                double b_sqr_dist = sqr_dist(prev.c, prev.n, next_B.c, next_B.n);
                next = a_sqr_dist < b_sqr_dist ? next_A : next_B;
            }
        }

        child[i] = next;
        clusts_visited[next.c] = 1;

    }
    
    free(clust_to_idx_A);
    free(clust_to_idx_B);
    free(clusts_visited);
}

// mutation that swaps two genes
void swap_mutate(gene* child) {

    int i = rand_idx(CLUSTER_COUNT);
    int j = rand_idx(CLUSTER_COUNT);
    
    gene temp = child[j];
    child[j] = child[i];
    child[i] = temp;
}

// mutation that randomizes a node index
void rand_mutate(gene* child) {

    int idx = rand_idx(CLUSTER_COUNT);
    int val = rand_idx(NODES_PER_CLUSTER-1)+1;
    child[idx].n = (child[idx].n + val) % NODES_PER_CLUSTER;

}

// mutation that randomizes a slice of node indexes
void segment_mutate(gene* child) {
    int start_idx = rand_idx(CLUSTER_COUNT);
    for (int i = 0; i < 10; i++) {
        int idx = (start_idx + i) % CLUSTER_COUNT;
        child[idx].n = rand_idx(NODES_PER_CLUSTER);
    }
}

// mutation that chooses a node index and replaces it with a node from the same cluster that minimizes the sum of the distances between it and the previouis and next nodes
void local_search_mutate(gene* child) {
    int idx_to_opt = rand_idx(CLUSTER_COUNT);
    int idx_prev = idx_to_opt == 0 ? CLUSTER_COUNT - 1 : idx_to_opt - 1;
    int idx_next = (idx_to_opt + 1) % CLUSTER_COUNT;
    
    int opt_cluster = child[idx_to_opt].c;

    int best_node = 0;
    double best_node_distance = INFINITY;

    for (int i = 0; i < NODES_PER_CLUSTER; i++) {
        double dist_from_prev = sqrt(sqr_dist(child[idx_prev].c, child[idx_prev].n, opt_cluster, i));
        double dist_from_next = sqrt(sqr_dist(child[idx_next].c, child[idx_next].n, opt_cluster, i));
        double total_dist = dist_from_next + dist_from_prev;

        if (total_dist < best_node_distance) {
            best_node = i;
            best_node_distance = total_dist;
        }
    }

    child[idx_to_opt].n = best_node;
}

// mutate a child
void mutate(gene* child) {
    if (rand_roll() < 0.05) rand_mutate(child);
    if (rand_roll() < 0.1) segment_mutate(child);
    if (rand_roll() < 0.041) swap_mutate(child);
    if (rand_roll() < 0.2) local_search_mutate(child);

}

// randomize the worst half of the population
void cataclysm(gene* population, int* ranks) {

    int temp;
    int* permutation = malloc(CLUSTER_COUNT * sizeof(int));

    for (int i = 0; i < CLUSTER_COUNT; i++) {
        permutation[i] = i;
    }

    for (int r = POP_SIZE - 1; r > POP_SIZE / 2; r--) {
        //shuffle perm
        for (int i = CLUSTER_COUNT - 1; i > 0; i--) {
            int j = rand_idx(i+1);
            temp = permutation[i];
            permutation[i] = permutation[j];
            permutation[j] = temp;
        }        
        // create the chrom
        for (int i = 0; i < CLUSTER_COUNT; i++) {
            int idx = ranks[r] * CLUSTER_COUNT + i;
            population[idx] = (gene){permutation[i], rand_idx(NODES_PER_CLUSTER)};
        }
    }
    free(permutation);
}

//print a chromosome
void print_chrom(gene* chrom) {
    for (int i = 0; i < CLUSTER_COUNT; i++) {
        printf("(%d, %d)->", chrom[i].c, chrom[i].n);
    }
    printf("(%d, %d)\n", chrom[0].c, chrom[0].n);
}


