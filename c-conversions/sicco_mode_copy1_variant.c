
#include "gtsp_common.h"
#include "gtsp_runners.h"

void run_sicco_mode_copy1(void) {
    const int NUM_CLUSTERS = 5;
    const int NODES_PER_CLUSTER = 5;
    const double NOISE_RANGE = 2000.0;
    const double SPREAD = 200.0;
    const int MAX_GENERATIONS = 500;
    const int POP_SIZE = 300;
    GTSPData data = create_scattered_data(NUM_CLUSTERS, NODES_PER_CLUSTER, NOISE_RANGE, SPREAD);
    Population pop = create_population(POP_SIZE, NUM_CLUSTERS);
    for (int i = 0; i < pop.size; i++) random_solution(&pop.items[i], NODES_PER_CLUSTER);
    evaluate_population(&data, &pop);
    sort_population(&pop);
    for (int g = 0; g < MAX_GENERATIONS; g++) {
        sequential_constructive_crossover(&data, &pop, 4, NODES_PER_CLUSTER);
        full_sweep_node_optimization(&data, &pop);
        two_opt_mutation(&data, &pop, 4);
        evaluate_population(&data, &pop);
        sort_population(&pop);
    }
    print_summary("sicco_mode_copy1", MAX_GENERATIONS, pop.items[0].fitness);
    destroy_population(&pop);
    free_gtsp_data(&data);
}
