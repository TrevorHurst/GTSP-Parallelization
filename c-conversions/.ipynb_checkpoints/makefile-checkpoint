
CC=gcc
CFLAGS=-O2 -std=c11 -fopenmp
LDFLAGS=-lm -fopenmp
COMMON=gtsp_common.o

all: working genetic_algorithm exploit exploit_parallel main sicco_mode sicco_mode_copy1

working: working_main.o working_variant.o $(COMMON)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

genetic_algorithm: genetic_algorithm_main.o genetic_algorithm_variant.o $(COMMON)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

exploit: exploit_main.o exploit_variant.o $(COMMON)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

exploit_parallel: exploit_parallel_main.o exploit_parallel_variant.o $(COMMON)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

main: main_main.o main_variant.o $(COMMON)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

sicco_mode: sicco_mode_main.o sicco_mode_variant.o $(COMMON)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

sicco_mode_copy1: sicco_mode_copy1_main.o sicco_mode_copy1_variant.o $(COMMON)
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

clean:
	rm -f *.o working genetic_algorithm exploit exploit_parallel main sicco_mode sicco_mode_copy1
