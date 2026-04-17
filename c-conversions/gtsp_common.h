
#ifndef GTSP_COMMON_H
#define GTSP_COMMON_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifdef _OPENMP
#include <omp.h>
#endif

typedef struct {
    int cluster_id;
    int node_id;
    double x;
    double y;
    int is_optimal;
} GTSPNode;

typedef struct {
    int num_clusters;
    int nodes_per_cluster;
    int total_nodes;
    GTSPNode *nodes;
    double *lookup_x;
    double *lookup_y;
} GTSPData;

typedef struct {
    int num_clusters;
    int *clusters;
    int *nodes;
    double fitness;
} Chromosome;

typedef struct {
    int size;
    int num_clusters;
    Chromosome *items;
} Population;

double urand_double(double a, double b);
int urand_int(int low, int high_exclusive);
void seed_rng(unsigned int seed);
GTSPData create_circle_data(int num_clusters, int nodes_per_cluster, double radius, double noise_range);
GTSPData create_scattered_data(int num_clusters, int nodes_per_cluster, double noise_range, double spread);
void free_gtsp_data(GTSPData *data);
Chromosome create_chromosome(int num_clusters);
Chromosome copy_chromosome(const Chromosome *src);
void destroy_chromosome(Chromosome *c);
Population create_population(int size, int num_clusters);
void destroy_population(Population *p);
void random_solution(Chromosome *c, int nodes_per_cluster);
double chromosome_fitness(const GTSPData *data, const Chromosome *c);
void evaluate_population(const GTSPData *data, Population *pop);
int compare_chromosomes(const void *a, const void *b);
void sort_population(Population *pop);
Chromosome tournament_selection(const Population *pop, int k);
Population rank_selection_vectorized(const Population *pop);
int get_better_step(const GTSPData *data, int curr_cluster, int curr_node, int c1, int n1, int c2, int n2);
Chromosome build_scx_child(const GTSPData *data, const Chromosome *p1, const Chromosome *p2, int nodes_per_cluster);
void sequential_constructive_crossover(const GTSPData *data, Population *pop, int elite_count, int nodes_per_cluster);
Chromosome build_partition_child(const GTSPData *data, const Chromosome *p1, const Chromosome *p2, int nodes_per_cluster);
void generalized_partition_crossover(const GTSPData *data, Population *pop, int elite_count, int nodes_per_cluster);
void swap_mutation(Population *pop, int elite_count, int nodes_per_cluster, double rate);
void greedy_insert_mutation(const GTSPData *data, Population *pop, int elite_count, int nodes_per_cluster, double rate);
void local_search_node_mutation(const GTSPData *data, Population *pop, int elite_count);
void two_opt_mutation(const GTSPData *data, Population *pop, int elite_count);
void full_sweep_node_optimization(const GTSPData *data, Population *pop);
Chromosome best_chromosome(const Population *pop);
void print_summary(const char *label, int generation, double fitness);
#endif
