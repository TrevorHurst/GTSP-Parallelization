from generate import *

df = load_gtsp_data()
(length, chrom) = load_chrom()

plot_solution(df, chrom, length)