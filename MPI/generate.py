import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import csv

NUM_CLUSTERS = 15
NODES_PER_CLUSTER = 250
NOISE_RANGE = 5000
RADIUS = 100
CENTER = (5000, 5000)

GRAPH_FILENAME = "GTSP_Test_Data.csv"
CHROM_FILENAME = "GTSP_Chrom.csv"

def generate_gtsp_data(filename="GTSP_Test_Data.csv"):
    data = []
    angle_step = (2 * math.pi) / NUM_CLUSTERS
    
    # Calculate the theoretical optimal path length (perimeter of the inscribed polygon)
    side_length = 2 * RADIUS * math.sin(math.pi / NUM_CLUSTERS)
    optimal_path_length = NUM_CLUSTERS * side_length
    
    for cluster_id in range(NUM_CLUSTERS):
        # 1. Optimal Node (The Needle)
        angle = cluster_id * angle_step
        opt_x = RADIUS * math.cos(angle) + CENTER[0]
        opt_y = RADIUS * math.sin(angle) + CENTER[1]
        
        # Pick which index is the "True" node
        optimal_idx = np.random.randint(0, NODES_PER_CLUSTER)
        
        for node_idx in range(NODES_PER_CLUSTER):
            is_optimal = node_idx == optimal_idx
            
            if is_optimal:
                x, y = opt_x, opt_y
                is_optimal = 1
            else:
                # Distractor Node
                x = np.random.uniform(-NOISE_RANGE, NOISE_RANGE)
                y = np.random.uniform(-NOISE_RANGE, NOISE_RANGE)
                is_optimal = 0
            
            data.append([cluster_id, node_idx, x, y, is_optimal])

    df = pd.DataFrame(data, columns=["ClusterID", "NodeID", "X", "Y", "IsOptimal"])
    df.to_csv(filename, index=False)
    
    print(f"Generated {len(df)} rows in '{filename}'")
    print(f"Theoretical Optimal Tour Length: {optimal_path_length:.4f}")
    
    return df

def write_random_chrom(filename=CHROM_FILENAME):
    length = ["bad"]
    clusters = np.random.permutation(NUM_CLUSTERS)
    nodes = np.random.randint(0, NODES_PER_CLUSTER, size=NUM_CLUSTERS)
    with open(filename, "w+", newline='') as file:
        wrtr = csv.writer(file, skipinitialspace=True)
        wrtr.writerow(length)
        wrtr.writerow(clusters)
        wrtr.writerow(nodes)

def load_gtsp_data(filename=GRAPH_FILENAME):
    return pd.read_csv(filename)

def load_chrom(filename=CHROM_FILENAME):
    with open(filename, "r", newline='') as file:
        rdr = csv.reader(file, skipinitialspace=True)
        length = next(rdr)[0]
        clusters = np.asarray(next(rdr)).astype('int')
        idxs = np.asarray(next(rdr)).astype('int')
    return (length, [clusters, idxs])


def plot_solution(df, chrom, tour_len):

    selected_nodes = []
    
    for i,j in zip(chrom[0],chrom[1]):
        selected_nodes.append(df[(df["ClusterID"] == i) & (df["NodeID"] == j)])
    sol = pd.concat(selected_nodes)
    
    plt.figure(figsize=(12, 10))
    
    # 1. Isolate the "Haystack" (Distractors) using the index filter
    distractors = df[~df.index.isin(sol.index)]
    
    plt.scatter(distractors["X"], distractors["Y"], 
                c=distractors["ClusterID"], cmap='nipy_spectral',
                alpha=0.3, s=20, label="Not Selected")

    
    # 2. Plot the "Needle" (Optimal Nodes)
    
    plt.scatter(sol["X"], sol["Y"], 
                c=sol["ClusterID"], cmap='nipy_spectral', 
                s=20, edgecolors='black', linewidth=1.5, zorder=2, 
                label="Selected Nodes")

    # 3. Draw the Path (The Tour)
    # Extract coordinates and append the first node to the end to close the loop
    tour_x = list(sol["X"]) + [sol["X"].iloc[0]]
    tour_y = list(sol["Y"]) + [sol["Y"].iloc[0]]
    
    # Plot the line
    plt.plot(tour_x, tour_y, color='black', linestyle='-', 
             linewidth=2, alpha=0.6, zorder=2, label="Tour Path")
    
    
    optimal = NUM_CLUSTERS * 2 * RADIUS * math.sin(math.pi / NUM_CLUSTERS)
    plt.title(f"GTSP Search Space: {NUM_CLUSTERS} Clusters | Length: {tour_len} | Optimal: {optimal}")
    plt.xlabel("X Coordinate")
    plt.ylabel("Y Coordinate")
    plt.legend(loc='upper right')
    plt.grid(True, linestyle='--', alpha=0.5)
    
    # Optional: Keep colorbar if you want to see the cluster mapping
    # plt.colorbar(label="Cluster ID") 
    
    plt.show()

if __name__ == "__main__":
    generate_gtsp_data()
    write_random_chrom()

#df = load_gtsp_data()
#chrom = load_chrom()

#plot_solution(df, chrom)
