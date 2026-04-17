
#include "gtsp_common.h"
#include "gtsp_runners.h"

void run_main_variant(void) {
    const int NUM_CLUSTERS = 50;
    const int NODES_PER_CLUSTER = 50;
    const double RADIUS = 10.0;
    const double NOISE_RANGE = 200.0;
    const int MAX_GENERATIONS = 500;
    const int POP_SIZE = 500;
    GTSPData data = create_circle_data(NUM_CLUSTERS, NODES_PER_CLUSTER, RADIUS, NOISE_RANGE);
    Population pop = create_population(POP_SIZE, NUM_CLUSTERS);
    for (int i = 0; i < pop.size; i++) random_solution(&pop.items[i], NODES_PER_CLUSTER);
    evaluate_population(&data, &pop);
    sort_population(&pop);
    for (int g = 0; g < MAX_GENERATIONS; g++) {
        Population selected = rank_selection_vectorized(&pop);
        destroy_population(&pop);
        pop = selected;
        sequential_constructive_crossover(&data, &pop, 10, NODES_PER_CLUSTER);
        generalized_partition_crossover(&data, &pop, 10, NODES_PER_CLUSTER);
        swap_mutation(&pop, 10, NODES_PER_CLUSTER, 0.15);
        full_sweep_node_optimization(&data, &pop);
        local_search_node_mutation(&data, &pop, 10);
        two_opt_mutation(&data, &pop, 10);
        evaluate_population(&data, &pop);
        sort_population(&pop);
    }
    print_summary("main", MAX_GENERATIONS, pop.items[0].fitness);
    destroy_population(&pop);
    free_gtsp_data(&data);
}
