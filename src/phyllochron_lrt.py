#!/usr/bin/env python3
"""Parametric-bootstrap likelihood-ratio test of Phyllochron's longitudinal constraints.

H0 is Phyllochron with longitudinal constraints; H1 is the same model without
them (--run-pp). Both are fitted to the same data with the same clone tree,
the same settings and a MIP gap of 0, so H0 is nested in H1 and
lambda = 2 * (logL_H1 - logL_H0) >= 0.

Each null replicate keeps the observed total read counts and H0's clone counts
per sample. It assigns H0's clone genotypes at random to the cells of each
sample and draws variant reads from a beta-binomial with mean
f = (1 - a) * x / 2 + (1 - x / 2) * a / 2 (x = 1 if the cell carries the
mutation) and precision --ado. Both models are then refitted, still with the
input tree. p = (1 + #{null lambda >= observed lambda}) / (1 + #replicates).

Replicates can be split across jobs with --first-replicate/--replicates and
merged with --combine. Replicate i uses the seed sequence (--seed, i), so the
split gives the same numbers as one run.
"""

import argparse
import glob
import os
import sys
import tempfile

import gurobipy as gp
import numpy as np
import pandas as pd
from scipy.stats import betabinom

from solveLongitudinallyObservedPerfectPhylogeny import solveLongitudinallyObservedPerfectPhylogeny
from phyllochron import str2bool


def read_mutation_tree(path):
    tree = pd.read_csv(path, sep='\t', index_col=False).values
    if any(isinstance(x, str) for x in tree.flatten()):
        tree = pd.read_csv(path, sep='\t', index_col=0).values
    return tree


def fit(args, mutation_tree, timepoints, df_total, df_variant, run_pp, prefix):
    """Fit one model; return (log-likelihood, cells x mutations genotype matrix, all solves optimal)."""
    solver = solveLongitudinallyObservedPerfectPhylogeny(
        mutation_tree, timepoints=timepoints, df_total_readcounts=df_total, df_variant_readcounts=df_variant,
        fp=args.a, fn=args.b, ado_precision=args.ado, z=args.z, threshold=args.threshold,
        timelimit=args.time_limit, threads=args.threads, prefix=prefix, run_pp=run_pp,
        use_COMPASS_likelihood=args.run_compass_likelihood, compass_seqerror=args.compass_seqerror, mip_gap=args.mip_gap,
        longitudinal_rule=args.longitudinal_rule)
    solver.solveML_LA()
    optimal = all(status == gp.GRB.OPTIMAL for status in solver.solve_statuses)
    return solver.likelihood, solver.solB.values.astype(int), optimal


def fit_both(args, mutation_tree, timepoints, df_total, df_variant, prefix):
    ll0, B0, opt0 = fit(args, mutation_tree, timepoints, df_total, df_variant, False, f'{prefix}_longitudinal')
    ll1, B1, opt1 = fit(args, mutation_tree, timepoints, df_total, df_variant, True, f'{prefix}_pp')
    lam = 2 * (ll1 - ll0)
    if lam < -1e-6:
        print(f"[WARNING] lambda = {lam:.4g} < 0: H0 is nested in H1, so a solve was not optimal", file=sys.stderr)
    return {"loglik_longitudinal": ll0, "loglik_pp": ll1, "lambda": lam, "optimal": opt0 and opt1}, B0


def null_variant_reads(B0, timepoints, total, fp, ado, rng):
    """Shuffle H0's genotypes among the cells of each sample and draw variant reads."""
    genotypes = np.empty_like(B0)
    for t in np.unique(timepoints):
        cells = np.flatnonzero(timepoints == t)
        genotypes[cells] = B0[rng.permutation(cells)]
    f = (1 - fp) * (genotypes / 2) + (1 - genotypes / 2) * (fp / 2)
    return betabinom.rvs(total, f * ado, (1 - f) * ado, random_state=rng)


def summarize(prefix):
    observed = pd.read_csv(f'{prefix}_lrt_observed.csv')
    files = sorted(glob.glob(f'{prefix}_lrt_null_*.csv'))
    if not files:
        raise SystemExit(f"no null replicate files {prefix}_lrt_null_*.csv")
    null = pd.concat([pd.read_csv(f) for f in files]).sort_values('replicate')
    if null['replicate'].duplicated().any():
        raise SystemExit("the null files overlap: the same replicate appears more than once")
    lam = float(observed['lambda'].iloc[0])
    n_ge = int((null['lambda'] >= lam - 1e-9).sum())
    summary = pd.DataFrame({
        "lambda": [lam], "replicates": [len(null)], "null_lambda_ge_observed": [n_ge],
        "p_value": [(1 + n_ge) / (1 + len(null))],
        "all_solves_optimal": [bool(observed['optimal'].all() and null['optimal'].all())]})
    summary.to_csv(f'{prefix}_lrt_summary.csv', index=False)
    print(summary.to_string(index=False))
    if not summary['all_solves_optimal'].iloc[0]:
        print("[WARNING] some solves stopped before proving optimality; the test is not reliable", file=sys.stderr)
    return summary


def main(args):
    if args.combine:
        summarize(args.o)
        return

    df_total = pd.read_csv(args.r, index_col=0)
    df_variant = pd.read_csv(args.v, index_col=0)
    if not (df_total.index.equals(df_variant.index) and df_total.columns.equals(df_variant.columns)):
        raise SystemExit("the total and variant read count files must have the same cells and mutations in the same order")
    timepoints = pd.read_csv(args.t, index_col=0)['timepoints'].values
    mutation_tree = read_mutation_tree(args.mutation_tree)
    total = df_total.values.astype(int)

    out_dir = os.path.dirname(os.path.abspath(args.o))
    os.makedirs(out_dir, exist_ok=True)

    observed_file = f'{args.o}_lrt_observed.csv'
    observed, B0 = fit_both(args, mutation_tree, timepoints, df_total, df_variant, f'{args.o}_observed')
    pd.DataFrame([observed]).to_csv(observed_file, index=False)
    pd.DataFrame(B0, index=df_total.index, columns=df_total.columns).to_csv(f'{args.o}_observed_longitudinal_B.csv')

    rows = []
    last = args.first_replicate + args.replicates - 1
    with tempfile.TemporaryDirectory() as work:
        for i in range(args.first_replicate, last + 1):
            rng = np.random.default_rng([args.seed, i])
            Q = null_variant_reads(B0, timepoints, total, args.a, args.ado, rng)
            df_null_variant = pd.DataFrame(Q, index=df_total.index, columns=df_total.columns)
            result, _ = fit_both(args, mutation_tree, timepoints, df_total, df_null_variant, f'{work}/rep{i}')
            rows.append({"replicate": i, "seed": args.seed, **result})
            print(f"replicate {i}: lambda = {result['lambda']:.4f}", file=sys.stderr)
    pd.DataFrame(rows).to_csv(f'{args.o}_lrt_null_{args.first_replicate}-{last}.csv', index=False)

    if not args.no_summary:
        summarize(args.o)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-r', type=str, help='csv file with total read count matrix')
    parser.add_argument('-v', type=str, help='csv file with variant read count matrix')
    parser.add_argument('-t', type=str, help='csv file with timepoints associated with cells')
    parser.add_argument('--mutation-tree', type=str, help='clone profile matrix of the tree, used for every fit')
    parser.add_argument('-z', type=int, help='exact number of clones that must be present (optional)')
    parser.add_argument('--threshold', type=float, default=0.05, help='fractional presence threshold [0.05]')
    parser.add_argument('-a', type=float, default=0.001, help='false positive error rate [0.001]')
    parser.add_argument('-b', type=float, default=0.001, help='false negative error rate [0.001]')
    parser.add_argument('--ado', type=float, default=15, help='precision parameter for ADO [15]')
    parser.add_argument('--run-compass-likelihood', type=str2bool, default=False, help='use the COMPASS likelihood (True/False)')
    parser.add_argument('--compass-seqerror', type=float, default=0.02, help="sequencing error rate in the COMPASS likelihood [0.02]")
    parser.add_argument('--longitudinal-rule', choices=['theorem', 'definitions'], default='theorem', help='see phyllochron.py [theorem]')
    parser.add_argument('--mip-gap', type=float, default=0.0, help='relative MIP gap; keep 0 so both fits are optimal [0]')
    parser.add_argument('--time-limit', type=int, default=1800, help='time limit per fit in seconds [1800]')
    parser.add_argument('--threads', type=int, default=1, help='Gurobi threads [1]')
    parser.add_argument('--replicates', type=int, default=100, help='number of null replicates in this job [100]')
    parser.add_argument('--first-replicate', type=int, default=0, help='index of the first replicate in this job [0]')
    parser.add_argument('--seed', type=int, default=0, help='base seed; replicate i uses the seed sequence (seed, i) [0]')
    parser.add_argument('--no-summary', action='store_true', help='skip the summary (for split jobs; run --combine afterwards)')
    parser.add_argument('--combine', action='store_true', help='only merge the null files for -o and write the summary')
    parser.add_argument('-o', type=str, required=True, help='output prefix')
    args = parser.parse_args(None if sys.argv[1:] else ['-h'])
    if not args.combine and None in (args.r, args.v, args.t, args.mutation_tree):
        parser.error("-r, -v, -t and --mutation-tree are required")
    main(args)
