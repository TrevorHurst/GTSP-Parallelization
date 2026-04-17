
#include "gtsp_common.h"
#include "gtsp_runners.h"

void run_working(void) {
    const int NUM_CLUSTERS = 20;
    const int NODES_PER_CLUSTER = 10;
    const double RADIUS = 50.0;
    const double NOISE_RANGE = 900.0;
    const int NUM_GENERATIONS = 100;
    GTSPData data = create_circle_data(NUM_CLUSTERS, NODES_PER_CLUSTER, RADIUS, NOISE_RANGE);
    Population pop = create_population(100, NUM_CLUSTERS);
    for (int i = 0; i < pop.size; i++) random_solution(&pop.items[i], NODES_PER_CLUSTER);
    evaluate_population(&data, &pop);
    sort_population(&pop);
    for (int g = 0; g < NUM_GENERATIONS; g++) {
        Population selected = rank_selection_vectorized(&pop);
        destroy_population(&pop);
        pop = selected;
        sequential_constructive_crossover(&data, &pop, 4, NODES_PER_CLUSTER);
        swap_mutation(&pop, 4, NODES_PER_CLUSTER, 0.20);
        greedy_insert_mutation(&data, &pop, 4, NODES_PER_CLUSTER, 0.12);
        evaluate_population(&data, &pop);
        sort_population(&pop);
    }
    print_summary("working", NUM_GENERATIONS, pop.items[0].fitness);
    destroy_population(&pop);
    free_gtsp_data(&data);
}
