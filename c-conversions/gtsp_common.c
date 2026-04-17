
#include "gtsp_common.h"
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double dist_xy(double x1, double y1, double x2, double y2) {
    double dx = x1 - x2;
    double dy = y1 - y2;
    return sqrt(dx * dx + dy * dy);
}

static int idx_of(const GTSPData *data, int cluster, int node) {
    return cluster * data->nodes_per_cluster + node;
}

double urand_double(double a, double b) {
    return a + (b - a) * ((double) rand() / (double) RAND_MAX);
}

int urand_int(int low, int high_exclusive) {
    return low + rand() % (high_exclusive - low);
}

void seed_rng(unsigned int seed) {
    srand(seed);
}

GTSPData create_circle_data(int num_clusters, int nodes_per_cluster, double radius, double noise_range) {
    GTSPData data;
    data.num_clusters = num_clusters;
    data.nodes_per_cluster = nodes_per_cluster;
    data.total_nodes = num_clusters * nodes_per_cluster;
    data.nodes = (GTSPNode *) calloc(data.total_nodes, sizeof(GTSPNode));
    data.lookup_x = (double *) calloc(data.total_nodes, sizeof(double));
    data.lookup_y = (double *) calloc(data.total_nodes, sizeof(double));
    double angle_step = (2.0 * M_PI) / (double) num_clusters;
    for (int c = 0; c < num_clusters; c++) {
        double angle = c * angle_step;
        double opt_x = radius * cos(angle);
        double opt_y = radius * sin(angle);
        int optimal_idx = urand_int(0, nodes_per_cluster);
        for (int n = 0; n < nodes_per_cluster; n++) {
            int idx = idx_of(&data, c, n);
            data.nodes[idx].cluster_id = c;
            data.nodes[idx].node_id = n;
            data.nodes[idx].is_optimal = (n == optimal_idx) ? 1 : 0;
            if (n == optimal_idx) {
                data.nodes[idx].x = opt_x;
                data.nodes[idx].y = opt_y;
            } else {
                data.nodes[idx].x = urand_double(-noise_range, noise_range);
                data.nodes[idx].y = urand_double(-noise_range, noise_range);
            }
            data.lookup_x[idx] = data.nodes[idx].x;
            data.lookup_y[idx] = data.nodes[idx].y;
        }
    }
    return data;
}

GTSPData create_scattered_data(int num_clusters, int nodes_per_cluster, double noise_range, double spread) {
    GTSPData data;
    data.num_clusters = num_clusters;
    data.nodes_per_cluster = nodes_per_cluster;
    data.total_nodes = num_clusters * nodes_per_cluster;
    data.nodes = (GTSPNode *) calloc(data.total_nodes, sizeof(GTSPNode));
    data.lookup_x = (double *) calloc(data.total_nodes, sizeof(double));
    data.lookup_y = (double *) calloc(data.total_nodes, sizeof(double));
    double *centers = (double *) calloc(num_clusters * 2, sizeof(double));
    for (int c = 0; c < num_clusters; c++) {
        centers[2 * c] = urand_double(-noise_range, noise_range);
        centers[2 * c + 1] = urand_double(-noise_range, noise_range);
    }
    for (int c = 0; c < num_clusters; c++) {
        for (int n = 0; n < nodes_per_cluster; n++) {
            int idx = idx_of(&data, c, n);
            data.nodes[idx].cluster_id = c;
            data.nodes[idx].node_id = n;
            data.nodes[idx].is_optimal = 0;
            data.nodes[idx].x = centers[2 * c] + urand_double(-spread, spread);
            data.nodes[idx].y = centers[2 * c + 1] + urand_double(-spread, spread);
            data.lookup_x[idx] = data.nodes[idx].x;
            data.lookup_y[idx] = data.nodes[idx].y;
        }
    }
    free(centers);
    return data;
}

void free_gtsp_data(GTSPData *data) {
    free(data->nodes);
    free(data->lookup_x);
    free(data->lookup_y);
    data->nodes = NULL;
    data->lookup_x = NULL;
    data->lookup_y = NULL;
}

Chromosome create_chromosome(int num_clusters) {
    Chromosome c;
    c.num_clusters = num_clusters;
    c.clusters = (int *) malloc(sizeof(int) * num_clusters);
    c.nodes = (int *) malloc(sizeof(int) * num_clusters);
    c.fitness = 0.0;
    return c;
}

Chromosome copy_chromosome(const Chromosome *src) {
    Chromosome c = create_chromosome(src->num_clusters);
    memcpy(c.clusters, src->clusters, sizeof(int) * src->num_clusters);
    memcpy(c.nodes, src->nodes, sizeof(int) * src->num_clusters);
    c.fitness = src->fitness;
    return c;
}

void destroy_chromosome(Chromosome *c) {
    free(c->clusters);
    free(c->nodes);
    c->clusters = NULL;
    c->nodes = NULL;
}

Population create_population(int size, int num_clusters) {
    Population p;
    p.size = size;
    p.num_clusters = num_clusters;
    p.items = (Chromosome *) malloc(sizeof(Chromosome) * size);
    for (int i = 0; i < size; i++) p.items[i] = create_chromosome(num_clusters);
    return p;
}

void destroy_population(Population *p) {
    for (int i = 0; i < p->size; i++) destroy_chromosome(&p->items[i]);
    free(p->items);
    p->items = NULL;
}

void random_solution(Chromosome *c, int nodes_per_cluster) {
    for (int i = 0; i < c->num_clusters; i++) c->clusters[i] = i;
    for (int i = c->num_clusters - 1; i > 0; i--) {
        int j = urand_int(0, i + 1);
        int t = c->clusters[i];
        c->clusters[i] = c->clusters[j];
        c->clusters[j] = t;
    }
    for (int i = 0; i < c->num_clusters; i++) c->nodes[i] = urand_int(0, nodes_per_cluster);
}

double chromosome_fitness(const GTSPData *data, const Chromosome *c) {
    double total = 0.0;
    for (int i = 0; i < c->num_clusters; i++) {
        int j = (i + 1) % c->num_clusters;
        int idx1 = idx_of(data, c->clusters[i], c->nodes[i]);
        int idx2 = idx_of(data, c->clusters[j], c->nodes[j]);
        total += dist_xy(data->lookup_x[idx1], data->lookup_y[idx1], data->lookup_x[idx2], data->lookup_y[idx2]);
    }
    return total;
}

void evaluate_population(const GTSPData *data, Population *pop) {
    #pragma omp parallel for if(pop->size > 64)
    for (int i = 0; i < pop->size; i++) pop->items[i].fitness = chromosome_fitness(data, &pop->items[i]);
}

int compare_chromosomes(const void *a, const void *b) {
    const Chromosome *x = (const Chromosome *) a;
    const Chromosome *y = (const Chromosome *) b;
    if (x->fitness < y->fitness) return -1;
    if (x->fitness > y->fitness) return 1;
    return 0;
}

void sort_population(Population *pop) {
    qsort(pop->items, pop->size, sizeof(Chromosome), compare_chromosomes);
}

Chromosome tournament_selection(const Population *pop, int k) {
    int best_idx = urand_int(0, pop->size);
    double best_fit = pop->items[best_idx].fitness;
    for (int i = 1; i < k; i++) {
        int idx = urand_int(0, pop->size);
        if (pop->items[idx].fitness < best_fit) {
            best_fit = pop->items[idx].fitness;
            best_idx = idx;
        }
    }
    return copy_chromosome(&pop->items[best_idx]);
}

Population rank_selection_vectorized(const Population *pop) {
    Population out = create_population(pop->size, pop->num_clusters);
    for (int i = 0; i < pop->size; i++) {
        int idx = i / 2;
        if (idx >= pop->size) idx = pop->size - 1;
        Chromosome tmp = copy_chromosome(&pop->items[idx]);
        destroy_chromosome(&out.items[i]);
        out.items[i] = tmp;
    }
    return out;
}

int get_better_step(const GTSPData *data, int curr_cluster, int curr_node, int c1, int n1, int c2, int n2) {
    int curr_idx = idx_of(data, curr_cluster, curr_node);
    int idx1 = idx_of(data, c1, n1);
    int idx2 = idx_of(data, c2, n2);
    double d1 = dist_xy(data->lookup_x[curr_idx], data->lookup_y[curr_idx], data->lookup_x[idx1], data->lookup_y[idx1]);
    double d2 = dist_xy(data->lookup_x[curr_idx], data->lookup_y[curr_idx], data->lookup_x[idx2], data->lookup_y[idx2]);
    return d1 <= d2 ? 1 : 2;
}

Chromosome build_scx_child(const GTSPData *data, const Chromosome *p1, const Chromosome *p2, int nodes_per_cluster) {
    int n = p1->num_clusters;
    Chromosome child = create_chromosome(n);
    int *visited = (int *) calloc(n, sizeof(int));
    int *pos1 = (int *) calloc(n, sizeof(int));
    int *pos2 = (int *) calloc(n, sizeof(int));
    for (int i = 0; i < n; i++) {
        pos1[p1->clusters[i]] = i;
        pos2[p2->clusters[i]] = i;
    }
    child.clusters[0] = p1->clusters[0];
    child.nodes[0] = p1->nodes[0];
    visited[child.clusters[0]] = 1;
    for (int i = 1; i < n; i++) {
        int curr_cluster = child.clusters[i - 1];
        int curr_node = child.nodes[i - 1];
        int idx1 = pos1[curr_cluster];
        int idx2 = pos2[curr_cluster];
        int c1 = p1->clusters[(idx1 + 1) % n];
        int n1 = p1->nodes[(idx1 + 1) % n];
        int c2 = p2->clusters[(idx2 + 1) % n];
        int n2 = p2->nodes[(idx2 + 1) % n];
        int pick_cluster = -1;
        int pick_node = -1;
        if (!visited[c1] && !visited[c2]) {
            int better = get_better_step(data, curr_cluster, curr_node, c1, n1, c2, n2);
            if (better == 1) { pick_cluster = c1; pick_node = n1; }
            else { pick_cluster = c2; pick_node = n2; }
        } else if (!visited[c1]) {
            pick_cluster = c1; pick_node = n1;
        } else if (!visited[c2]) {
            pick_cluster = c2; pick_node = n2;
        } else {
            for (int k = 0; k < n; k++) {
                if (!visited[k]) {
                    pick_cluster = k;
                    pick_node = urand_int(0, nodes_per_cluster);
                    break;
                }
            }
        }
        child.clusters[i] = pick_cluster;
        child.nodes[i] = pick_node;
        visited[pick_cluster] = 1;
    }
    free(visited);
    free(pos1);
    free(pos2);
    return child;
}

void sequential_constructive_crossover(const GTSPData *data, Population *pop, int elite_count, int nodes_per_cluster) {
    Population next = create_population(pop->size, pop->num_clusters);
    for (int i = 0; i < elite_count; i++) {
        destroy_chromosome(&next.items[i]);
        next.items[i] = copy_chromosome(&pop->items[i]);
    }
    for (int i = elite_count; i < pop->size; i++) {
        Chromosome p1 = tournament_selection(pop, 3);
        Chromosome p2 = tournament_selection(pop, 3);
        Chromosome child = build_scx_child(data, &p1, &p2, nodes_per_cluster);
        destroy_chromosome(&p1);
        destroy_chromosome(&p2);
        destroy_chromosome(&next.items[i]);
        next.items[i] = child;
    }
    destroy_population(pop);
    *pop = next;
}

Chromosome build_partition_child(const GTSPData *data, const Chromosome *p1, const Chromosome *p2, int nodes_per_cluster) {
    int n = p1->num_clusters;
    Chromosome child = create_chromosome(n);
    int cut1 = urand_int(0, n);
    int cut2 = urand_int(0, n);
    if (cut1 > cut2) { int t = cut1; cut1 = cut2; cut2 = t; }
    int *used = (int *) calloc(n, sizeof(int));
    for (int i = cut1; i <= cut2; i++) {
        child.clusters[i] = p1->clusters[i];
        child.nodes[i] = p1->nodes[i];
        used[child.clusters[i]] = 1;
    }
    int write = (cut2 + 1) % n;
    for (int i = 0; i < n; i++) {
        int j = (cut2 + 1 + i) % n;
        int c = p2->clusters[j];
        if (!used[c]) {
            child.clusters[write] = c;
            child.nodes[write] = p2->nodes[j];
            used[c] = 1;
            write = (write + 1) % n;
        }
    }
    for (int i = 0; i < n; i++) {
        if (child.nodes[i] < 0 || child.nodes[i] >= nodes_per_cluster) child.nodes[i] = urand_int(0, nodes_per_cluster);
    }
    free(used);
    return child;
}

void generalized_partition_crossover(const GTSPData *data, Population *pop, int elite_count, int nodes_per_cluster) {
    Population next = create_population(pop->size, pop->num_clusters);
    for (int i = 0; i < elite_count; i++) {
        destroy_chromosome(&next.items[i]);
        next.items[i] = copy_chromosome(&pop->items[i]);
    }
    for (int i = elite_count; i < pop->size; i++) {
        Chromosome p1 = tournament_selection(pop, 3);
        Chromosome p2 = tournament_selection(pop, 3);
        Chromosome child = build_partition_child(data, &p1, &p2, nodes_per_cluster);
        destroy_chromosome(&p1);
        destroy_chromosome(&p2);
        destroy_chromosome(&next.items[i]);
        next.items[i] = child;
    }
    destroy_population(pop);
    *pop = next;
}

void swap_mutation(Population *pop, int elite_count, int nodes_per_cluster, double rate) {
    for (int i = elite_count; i < pop->size; i++) {
        if (urand_double(0.0, 1.0) < rate) {
            int a = urand_int(0, pop->num_clusters);
            int b = urand_int(0, pop->num_clusters);
            int tc = pop->items[i].clusters[a];
            pop->items[i].clusters[a] = pop->items[i].clusters[b];
            pop->items[i].clusters[b] = tc;
            int tn = pop->items[i].nodes[a];
            pop->items[i].nodes[a] = pop->items[i].nodes[b];
            pop->items[i].nodes[b] = tn;
        }
        if (urand_double(0.0, 1.0) < rate) {
            int p = urand_int(0, pop->num_clusters);
            pop->items[i].nodes[p] = urand_int(0, nodes_per_cluster);
        }
    }
}

void greedy_insert_mutation(const GTSPData *data, Population *pop, int elite_count, int nodes_per_cluster, double rate) {
    for (int i = elite_count; i < pop->size; i++) {
        if (urand_double(0.0, 1.0) >= rate) continue;
        int from = urand_int(0, pop->num_clusters);
        int to = urand_int(0, pop->num_clusters);
        if (from == to) continue;
        int c = pop->items[i].clusters[from];
        int n = pop->items[i].nodes[from];
        if (from < to) {
            for (int j = from; j < to; j++) {
                pop->items[i].clusters[j] = pop->items[i].clusters[j + 1];
                pop->items[i].nodes[j] = pop->items[i].nodes[j + 1];
            }
        } else {
            for (int j = from; j > to; j--) {
                pop->items[i].clusters[j] = pop->items[i].clusters[j - 1];
                pop->items[i].nodes[j] = pop->items[i].nodes[j - 1];
            }
        }
        pop->items[i].clusters[to] = c;
        pop->items[i].nodes[to] = n;
        if (urand_double(0.0, 1.0) < 0.3) pop->items[i].nodes[to] = urand_int(0, nodes_per_cluster);
    }
    (void) data;
}

void local_search_node_mutation(const GTSPData *data, Population *pop, int elite_count) {
    int nodes_per_cluster = data->nodes_per_cluster;
    for (int i = elite_count; i < pop->size; i++) {
        for (int pos = 0; pos < pop->num_clusters; pos++) {
            int prev = (pos - 1 + pop->num_clusters) % pop->num_clusters;
            int next = (pos + 1) % pop->num_clusters;
            int prev_idx = idx_of(data, pop->items[i].clusters[prev], pop->items[i].nodes[prev]);
            int next_idx = idx_of(data, pop->items[i].clusters[next], pop->items[i].nodes[next]);
            int curr_cluster = pop->items[i].clusters[pos];
            double best = 1e300;
            int best_node = pop->items[i].nodes[pos];
            for (int n = 0; n < nodes_per_cluster; n++) {
                int cand = idx_of(data, curr_cluster, n);
                double fit = dist_xy(data->lookup_x[prev_idx], data->lookup_y[prev_idx], data->lookup_x[cand], data->lookup_y[cand]) +
                             dist_xy(data->lookup_x[cand], data->lookup_y[cand], data->lookup_x[next_idx], data->lookup_y[next_idx]);
                if (fit < best) {
                    best = fit;
                    best_node = n;
                }
            }
            pop->items[i].nodes[pos] = best_node;
        }
    }
}

void two_opt_mutation(const GTSPData *data, Population *pop, int elite_count) {
    for (int p = elite_count; p < pop->size; p++) {
        for (int i = 0; i < pop->num_clusters - 2; i++) {
            for (int j = i + 2; j < pop->num_clusters; j++) {
                int next_j = (j + 1) % pop->num_clusters;
                if (next_j == i) continue;
                Chromosome *c = &pop->items[p];
                int a = idx_of(data, c->clusters[i], c->nodes[i]);
                int b = idx_of(data, c->clusters[i + 1], c->nodes[i + 1]);
                int d = idx_of(data, c->clusters[j], c->nodes[j]);
                int e = idx_of(data, c->clusters[next_j], c->nodes[next_j]);
                double oldd = dist_xy(data->lookup_x[a], data->lookup_y[a], data->lookup_x[b], data->lookup_y[b]) +
                              dist_xy(data->lookup_x[d], data->lookup_y[d], data->lookup_x[e], data->lookup_y[e]);
                double newd = dist_xy(data->lookup_x[a], data->lookup_y[a], data->lookup_x[d], data->lookup_y[d]) +
                              dist_xy(data->lookup_x[b], data->lookup_y[b], data->lookup_x[e], data->lookup_y[e]);
                if (newd + 1e-9 < oldd) {
                    while (i + 1 < j) {
                        int tc = c->clusters[i + 1];
                        c->clusters[i + 1] = c->clusters[j];
                        c->clusters[j] = tc;
                        int tn = c->nodes[i + 1];
                        c->nodes[i + 1] = c->nodes[j];
                        c->nodes[j] = tn;
                        i++;
                        j--;
                    }
                    break;
                }
            }
        }
    }
}

void full_sweep_node_optimization(const GTSPData *data, Population *pop) {
    int loops = 2;
    for (int p = 0; p < pop->size; p++) {
        for (int sweep = 0; sweep < loops; sweep++) {
            for (int pos = 0; pos < pop->num_clusters; pos++) {
                int prev = (pos - 1 + pop->num_clusters) % pop->num_clusters;
                int next = (pos + 1) % pop->num_clusters;
                int prev_idx = idx_of(data, pop->items[p].clusters[prev], pop->items[p].nodes[prev]);
                int next_idx = idx_of(data, pop->items[p].clusters[next], pop->items[p].nodes[next]);
                int curr_cluster = pop->items[p].clusters[pos];
                double best = 1e300;
                int best_node = pop->items[p].nodes[pos];
                for (int n = 0; n < data->nodes_per_cluster; n++) {
                    int cand = idx_of(data, curr_cluster, n);
                    double fit = dist_xy(data->lookup_x[prev_idx], data->lookup_y[prev_idx], data->lookup_x[cand], data->lookup_y[cand]) +
                                 dist_xy(data->lookup_x[cand], data->lookup_y[cand], data->lookup_x[next_idx], data->lookup_y[next_idx]);
                    if (fit < best) { best = fit; best_node = n; }
                }
                pop->items[p].nodes[pos] = best_node;
            }
        }
    }
}

Chromosome best_chromosome(const Population *pop) {
    return copy_chromosome(&pop->items[0]);
}

void print_summary(const char *label, int generation, double fitness) {
    printf("%s generation=%d best_fitness=%.6f\n", label, generation, fitness);
}
