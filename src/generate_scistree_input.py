from collections import defaultdict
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

def likelihood_GATK(ref_counts, alt_counts, ado=0.2, seqerr=0.01):
    """
    Compute GATK-style likelihoods for genotypes 0/0, 0/1, 1/1 given ref/alt counts,
    accounting for allele dropout (ADO) and sequencing error.

    Args:
        ref_counts: np.array of reference allele counts
        alt_counts: np.array of alternate allele counts
        ado: allele dropout probability
        seqerr: sequencing error probability

    Returns:
        l00, l01, l11: likelihoods for genotypes 0/0, 0/1, 1/1
    """
    ref_counts = ref_counts.astype(float)
    alt_counts = alt_counts.astype(float)

    # Log probabilities for sequencing error model
    log_p00 = np.log(1 - seqerr)
    log_p01 = np.log(seqerr)
    log_p10 = np.log(seqerr)
    log_p11 = np.log(1 - seqerr)

    # Homozygous reference
    l00 = np.exp(ref_counts * log_p00 + alt_counts * log_p01)

    # Heterozygous with ADO
    # First part: no dropout
    het_no_ado = ref_counts * np.log(0.5 * np.exp(log_p00) + 0.5 * np.exp(log_p10)) + \
                 alt_counts * np.log(0.5 * np.exp(log_p01) + 0.5 * np.exp(log_p11))
    l01 = (1 - ado) * np.exp(het_no_ado)
    
    # Second part: allele dropout occurs on one allele
    ado_term = 0.5 * ado * (
        np.exp(ref_counts * log_p00 + alt_counts * log_p10) +  # dropout on alt
        np.exp(ref_counts * log_p10 + alt_counts * log_p11)    # dropout on ref
    )
    l01 += ado_term

    # Homozygous alternate
    l11 = np.exp(ref_counts * log_p10 + alt_counts * log_p11)

    return l00, l01, l11


def posterior_probability_GATK(l00, l01, l11, prior_ref=0.5, margin=1e-5):
    """
    Compute posterior probability that a SNV is homozygous reference (0/0)
    given the GATK-style likelihoods and prior.
    """
    g00 = prior_ref**2 * l00
    g01 = 2 * prior_ref * (1 - prior_ref) * l01
    g11 = (1 - prior_ref)**2 * l11

    g = g00 / (g00 + g01 + g11)
    g = np.clip(np.round(g, 5), a_min=margin, a_max=1 - margin)
    return g


def allele_frequency(l00, l01, l11):
    """
    Calculate the allele frequency for each site.
    """
    ml_gt = np.argmax(np.concatenate([l00[:, :, np.newaxis], l01[:, :, np.newaxis], l11[:, :, np.newaxis]], axis=-1), axis=-1)
    af = np.mean(ml_gt, axis=-1) / 2
    af = af[:, np.newaxis]
    return 1 - af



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
    

    variant = df_variant.values
    total = df_total.values


    print(variant)

    l00, l01, l11 = likelihood_GATK(total-variant, variant, ado=0.2, seqerr=0.01)
    #af = allele_frequency(l00, l01, l11)
    #posterior = posterior_probability_GATK(l00, l01, l11, prior_ref=af)

    matrix_T = l00.T

    # Create row and column labels
    row_labels = [f"snp{i+1}" for i in range(matrix_T.shape[0])]
    col_labels = [f"c{i+1}" for i in range(matrix_T.shape[1])]

    # Convert to DataFrame with labeled rows and columns
    df = pd.DataFrame(matrix_T, index=row_labels, columns=col_labels)

    df.to_csv(f'{prefix}scistree2_{ncells}_{t}_{error_rate}_{sd}_probs.csv', sep='\t')
    print(f'{prefix}scistree2_{ncells}_{t}_{error_rate}_{sd}_probs.csv')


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

