#include <stdio.h>

//input graph
const char GRAPH_FILENAME[] = "GTSP_Test_Data.csv";

//output chromosome
const char CHROM_FILENAME[] = "GTSP_Chrom.csv";

// number of clusters in the graph
int CLUSTER_COUNT;

// number of nodes per cluster in the graph
int NODES_PER_CLUSTER;

// Maps idxs to graph X values
// calculate the index with cluster_id * CLUSTER_COUNT + node_id
double* Xs;

// Maps idxs to graph Y values
// calculate the index with cluster_id * CLUSTER_COUNT + node_id
double* Ys;

// open the graph and initialize the data
void read_graph() {

    FILE* f = fopen(GRAPH_FILENAME, "r");

    // first scan through the whole file and get the number of clusters and nodes per cluster
    fscanf(f, "%*s");  // throw away header line

    CLUSTER_COUNT = 0;
    NODES_PER_CLUSTER = 0;
    int n, c;
    while (1) {
        fscanf(f, "%d,%d,%*s", &c, &n);
        if (c > CLUSTER_COUNT) CLUSTER_COUNT = c;
        if (n > NODES_PER_CLUSTER) NODES_PER_CLUSTER = n;
        if (feof(f)) break;
    }

    // switch from hi-index to count
    CLUSTER_COUNT++;
    NODES_PER_CLUSTER++;

    int node_count = CLUSTER_COUNT * NODES_PER_CLUSTER;

    fseek(f, 0, SEEK_SET); // go back to the start
    fscanf(f, "%*s");  // throw away header line

    Xs = malloc(node_count * sizeof(double));
    Ys = malloc(node_count * sizeof(double));

    // populate Xs and Ys
    double x, y;
    for (int i = 0; i < node_count; i++) {
        fscanf(f, "%d,%d,%lf,%lf,%*d", &c, &n, &x, &y);
        int idx = c * CLUSTER_COUNT + n;
        Xs[idx] = x;
        Ys[idx] = y;
    }
    fclose(f);
}

// get the coords of a node
void coords(int cluster_id, int node_id, double* x, double* y) {
    //printf("%d,%d", cluster_id, node_id);
    int idx = cluster_id * NODES_PER_CLUSTER + node_id;
    //printf("  (%lf, %lf)\n", Xs[graph_lookup[lkp_idx]], Ys[graph_lookup[lkp_idx]]);
    //if(lkp_idx > NODES_PER_CLUSTER * CLUSTER_COUNT) printf("uh oh...\n");
    *x = Xs[idx];
    *y = Ys[idx];
}

// get the sqr distance between two nodes
double sqr_dist(int cluster_id_a, int node_id_a, int cluster_id_b, int node_id_b) {
    double ax, ay, bx, by;
    coords(cluster_id_a, node_id_a, &ax, &ay);
    coords(cluster_id_b, node_id_b, &bx, &by);
    
    ax -= bx;
    ax *= ax;
    ay -= by;
    ay *= ay;
    return ax + ay;
}

void free_graph() {
    free(Xs);
    free(Ys);
}