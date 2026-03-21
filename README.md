# GTSP-Evolutionary-Algorithms
This repository contains my implementation of evolutionary computation algorithms to solve the Generalized Traveling Salesman Problem (GTSP). 

This is part of a Software Project for CS 4623/6623 and a Software Parallelization Project for CS 4373/6373 at the University of Tulsa.

# Note for Undergraduates participating in CS 4373
You guys are more than welcome to contribute in any way you see fit!  Particularly in the parallelization techniques but, also in the initial genetic algorithm, if you have ideas on modifying any of the things specified below, we can absolutely try them out!

## Project Scope
The goal of this project is to implement three distinct algorithms from scratch:
1. Simple Genetic Algorithm (SGA)
2. Simulated Annealing (SA)
3. "Foolish" Hill Climbing

---

## Part I: Simple Genetic Algorithm (SGA)

### A. Core Architecture
* **Chromosome Representation:** A two-part chromosome. The first half represents the order of traversal through each group; the second half represents which specific individual from the group to visit.
* **Fitness Function:** The total length of the path created by traversing the individuals selected from each group in the proposed order. (Lower is better).
* **Population Size:** Initial testing will begin with ~100 individuals, subject to experimental tuning.
* **Elitism:** Implemented. The best individual(s) will automatically carry over to the next generation.
* **GA Type:** Generational GA.

### B. Initialization & Termination
* **Initial Population:** Generated randomly, though alternative heuristics may be explored for comparison.
* **Termination Condition:** The algorithm will terminate using a combination approach: either when the population converges (variance of fitness values is within 1%) OR after a maximum number of generations is reached, whichever comes first.

### C. Operators & Rates
* **Selection Techniques:** 1. Tournament Selection
    2. Rank Selection
* **Crossover (Rate: 100%):** 1. Sequential Constructive Crossover
    2. Generalized Partition Crossover
* **Mutation (Rate: 1-5%):**
    1. Swap Mutation
    2. Greedy Insert Mutation

---

## Part II & III: Simulated Annealing & Hill Climbing

### Simulated Annealing (SA)
* **Perturbation Operators:** The SA will utilize the same two mutation operators developed for the SGA (Swap and Greedy Insert) as its perturbation functions.
* **Parameters:** Initial temperature ($T_0$), cooling rate ($\alpha$), and inner loop iterations ($\beta$) will be tuned during testing.

### "Foolish" Hill Climbing
* **Architecture:** A modified version of the SA algorithm that strictly refuses any worse solutions. It will only accept strictly improving or equal moves.

---

## Datasets
Datasets will be manually generated to thoroughly test the algorithms across different complexities:
* **Small/Toy Dataset:** A contrived dataset with an obvious, known optimal solution to prove algorithmic correctness.
* **Medium Dataset:** Increased node/group count to test efficiency.
* **Large Datasets:** Multiple large sets to stress-test parallelization and runtime limits.
