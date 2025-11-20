import numpy as np
import scipy.stats
from scipy.stats import betabinom
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
import networkx as nx
import seaborn as sns
import argparse
import sys
import math


def parse_variants(strings):
    out = []
    for s in strings:
        chrom, pos, rest = s.split(':', 2)
        left_allele, right_allele = rest.split('/')
        

        left = left_allele[0]             # always first character
        # find first differing alphabetic char on the right
        right = next((ch for ch in right_allele if ch.isalpha() and ch != left), None)

        # if none found, choose random nucleotide from SCTG
        if right is None:
            for ch in "ACTG":
                if ch != left:
                    right = ch
                    break



        out.append((chrom, int(pos), left, right))
    return out

def main(args):
    t = args.t
    error_rate = args.error_rate
    read_depth = args.rd
    ado = args.ado
    ncells = args.ncells
    nmutations = args.nmutations
    prefix = args.o
    sd = args.sd
    np.random.seed(args.sd)


    df_variant = pd.read_csv(f'{prefix}phyllochron_{ncells}_{t}_{error_rate}_{sd}_variant_readcounts.csv', index_col=0)
    df_total = pd.read_csv(f'{prefix}phyllochron_{ncells}_{t}_{error_rate}_{sd}_total_readcounts.csv', index_col=0)
    

    variant_counts = df_variant.values
    total_counts = df_total.values

    #parsed = parse_variants(df_variant.columns)
    n_rows, n_muts = variant_counts.shape
    out_lines = []

    #for col, (chrom, pos, left, right) in enumerate(parsed):
    for i in range(n_muts):
        line_parts = ['chr1', str(i), 'A', 'T']

        chrom = 'chr1'
        pos = i

        left_idx  = 0 #base_index(left)
        right_idx = 1 #base_index(right)

        for r in range(n_rows):
            total = total_counts[r, i]
            var   = variant_counts[r, i]

            # A,C,T,G values
            vals = [0, 0, 0, 0]

            # right base gets variant count
            if right_idx != -1:
                vals[right_idx] = int(var)

            # left base gets total - variant
            if left_idx != -1:
                vals[left_idx] = int(total - var)

            # append as comma-separated string
            line_parts.append(",".join(str(v) for v in vals))

        out_lines.append("\t".join(line_parts))

    # Save TSV
    with open(f"/n/fs/ragr-research/users/aj7381/Phyllochron/simulations/{prefix}phalcon_{ncells}_{t}_{error_rate}_{sd}_rc.tsv", "w") as f:
        f.write("\n".join(out_lines))



    


if __name__ == "__main__":
  parser = argparse.ArgumentParser()
  parser.add_argument('-t', type=int, help='number of timepoint samples to simulate')
  parser.add_argument('-rd', type=int, help='average sequencing read depth')
  parser.add_argument('--ado', type=int, help='ADO precision parameter')
  parser.add_argument('--sd', type=int, help='seed instance for reproducibility')
  parser.add_argument('--ncells', type=int, help='number of cells sequenced per sample')
  parser.add_argument('--error-rate', type=float, help='error rate to simulate under')
  parser.add_argument('--nmutations', type=int, help='number of somatic mutations sequenced')
  parser.add_argument('-o', type=str, help='filepath of output files')

  args = parser.parse_args(None if sys.argv[1:] else ['-h']) 
  main(args)

