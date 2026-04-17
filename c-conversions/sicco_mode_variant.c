
#include "gtsp_common.h"
#include "gtsp_runners.h"

void run_sicco_mode(void) {
    const int NUM_CLUSTERS = 10;
    const int NODES_PER_CLUSTER = 10;
    const double RADIUS = 20.0;
    const double NOISE_RANGE = 200.0;
    const int MAX_GENERATIONS = 700;
    const int POP_SIZE = 500;
    const int EARLY_STOP_PATIENCE = 120;
    GTSPData data = create_circle_data(NUM_CLUSTERS, NODES_PER_CLUSTER, RADIUS, NOISE_RANGE);
    Population pop = create_population(POP_SIZE, NUM_CLUSTERS);
    for (int i = 0; i < pop.size; i++) random_solution(&pop.items[i], NODES_PER_CLUSTER);
    evaluate_population(&data, &pop);
    sort_population(&pop);
    double best = pop.items[0].fitness;
    int patience = 0;
    for (int g = 0; g < MAX_GENERATIONS && patience < EARLY_STOP_PATIENCE; g++) {
        sequential_constructive_crossover(&data, &pop, 6, NODES_PER_CLUSTER);
        full_sweep_node_optimization(&data, &pop);
        two_opt_mutation(&data, &pop, 6);
        evaluate_population(&data, &pop);
        sort_population(&pop);
        if (pop.items[0].fitness + 1e-9 < best) {
            best = pop.items[0].fitness;
            patience = 0;
        } else {
            patience++;
        }
    }
    print_summary("sicco_mode", MAX_GENERATIONS, pop.items[0].fitness);
    destroy_population(&pop);
    free_gtsp_data(&data);
}
