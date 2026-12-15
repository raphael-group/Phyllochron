#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed August 28 2024

@author: Akhil Jakatdar
"""

import pandas as pd
import sys
import argparse
import numpy as np
import networkx as nx

from solveLongitudinallyObservedPerfectPhylogeny import solveLongitudinallyObservedPerfectPhylogeny

def str2bool(value):
    """Parse True/False flag values; argparse's type=bool treats any non-empty string (even 'False') as True."""
    if isinstance(value, bool):
        return value
    if value.lower() in ('true', 't', 'yes', 'y', '1'):
        return True
    if value.lower() in ('false', 'f', 'no', 'n', '0'):
        return False
    raise argparse.ArgumentTypeError(f"expected True or False, got '{value}'")

def tree_to_newick(T, root=None):
    if root is None:
        roots = list(filter(lambda p: p[1] == 0, T.in_degree()))
        assert 1 == len(roots)
        root = roots[0][0]
    subgs = []
    while len(T[root]) == 1:
        root = list(T[root])[0]
    for child in T[root]:
        while len(T[child]) == 1:
            child = list(T[child])[0]
        if len(T[child]) > 0:
            child_newick = tree_to_newick(T, root=child)
            if child_newick != '()':
                subgs.append(child_newick)
        else:
            #if child.startswith('s'):
            subgs.append(child)
    # return "(" + ','.join(map(str, subgs)) + ")"
    if len(subgs) == 1:
        return str(subgs[0])
    else:
        return "(" + ','.join(map(str, subgs)) + ")"

def main(args):
    if args.i is not None:
        df_character_matrix = pd.read_csv(f'{args.i}', index_col = 0)
    if args.r is not None:
        df_total_readcounts = pd.read_csv(f'{args.r}', index_col = 0)
    if args.v is not None:
        df_variant_readcounts = pd.read_csv(f'{args.v}', index_col = 0)
    if args.mutation_tree is not None:
        # set index_col = False for simulations
        mutation_tree = pd.read_csv(f'{args.mutation_tree}', sep='\t', index_col = False).values
        if all(not isinstance(x, str) for x in mutation_tree.flatten()) == False:
            mutation_tree = pd.read_csv(f'{args.mutation_tree}', sep='\t', index_col = 0).values
    if args.t is not None:
        timepoints = pd.read_csv(f'{args.t}', index_col = 0)['timepoints'].values
    compass_assignment = None
    if args.compass_assignment is not None:
        compass_assignment = pd.read_csv(f'{args.compass_assignment}', sep='\t', index_col = 0).values


    fp = args.a
    fn = args.b
    ado = args.ado
    run_pp = args.run_pp
    search_options = dict(mip_gap=args.mip_gap, spr_search=args.spr_search, spr_max_iter=args.spr_max_iter,
                          longitudinal_rule=args.longitudinal_rule)

    if args.r is not None:
        solver = solveLongitudinallyObservedPerfectPhylogeny(mutation_tree, timepoints=timepoints, df_total_readcounts=df_total_readcounts,
                                       df_variant_readcounts=df_variant_readcounts, fp=fp, fn=fn,
                                       ado_precision = ado, z=args.z, threshold=args.threshold, timelimit=args.time_limit, prefix=args.o, run_pp = run_pp, brute_force = args.brute_force_search, use_COMPASS_likelihood = args.run_compass_likelihood,
                                       compass_seqerror=args.compass_seqerror,
                                       compass_assignment=compass_assignment, **search_options)
    else:
        solver = solveLongitudinallyObservedPerfectPhylogeny(mutation_tree, timepoints=timepoints, df_character_matrix=df_character_matrix,
                                        fp=fp, fn=fn, ado_precision = ado, z=args.z, threshold=args.threshold, timelimit=args.time_limit, prefix=args.o, run_pp = run_pp, brute_force = args.brute_force_search, **search_options)
        
    solver.solveML_LA()
    prefix = args.o
    solver.writeSolution(f'{prefix}_B.csv')
    solver.writeDOT(f'{prefix}_tree.dot')
    solver.writeDOT(f'{prefix}_tree_without_cells.dot', withcells=False)
    
    if solver.solT_cell is not None:
        with open(f'{prefix}_tree.newick', 'w') as out:
                out.write(tree_to_newick(solver.solT_cell) + ';')
        nx.write_graphml(solver.solT_cell, f'{prefix}_tree.graphml')
    
if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', type=str, help='csv file with mutation matrixd')
    parser.add_argument('-r', type=str, help='csv file with total read count matrix')
    parser.add_argument('-v', type=str, help='csv file with variant read count matrix')
    parser.add_argument('-t', type=str, help='csv file with timepoints associated with cells (in the same order that the cells appear in other input files)')
    parser.add_argument('--mutation-tree', type=str, help='csv file with mutation tree encoded by clone profile matrix')
    parser.add_argument('--brute-force-search', type=str2bool, help='also score every rooted tree on the mutations (one clone per mutation) and keep the best tree, the input tree included; practical up to about 6 mutations (True/False)', default=False)
    parser.add_argument('--spr-search', type=str2bool, help='hill-climb from the best tree by subtree-prune-and-regraft moves on the clone tree; one MILP per neighbouring tree (True/False)', default=False)
    parser.add_argument('--spr-max-iter', type=int, help='maximum number of SPR moves for --spr-search [10]', default=10)
    parser.add_argument('--longitudinal-rule', choices=['theorem', 'definitions'], default='theorem',
                        help="when a clone may first appear relative to its nearest present ancestor: 'theorem' (Theorem 4.2) requires it to appear "
                             "no later than the ancestor's last sample; 'definitions' (the preprint's definitions and printed MILP) also allows the "
                             "sample right after it [theorem]")
    parser.add_argument('-z', type=int, help='exact number of clones that must be present in the solution (optional)')
    parser.add_argument('--threshold', type=float, help='fractional threshold: minimum fraction of cells at a sample assigned to a clone for that clone to be present in that sample, rounded up to whole cells; 1 means at least one cell [0.05]', default=0.05)
    parser.add_argument('-a', type=float, help='false positive error rate [0.001]', default = 0.001)
    parser.add_argument('-b', type=float, help='false negative error rate [0.001]', default = 0.001)
    parser.add_argument('--ado', type=float, help='precision parameter for ADO', default=15)
    parser.add_argument('-o', type=str, help='output prefix', required=True)
    parser.add_argument('--time-limit', type=int, help='time limit in seconds [1800]', default = 1800)
    parser.add_argument('--mip-gap', type=float, help="relative MIP gap at which Gurobi stops (Gurobi's MIPGap); 0 proves optimality, as the likelihood-ratio test needs [Gurobi default, 1e-4]", default=None)
    parser.add_argument('--run-pp', type=str2bool, help='run Phyllochron without longitudinal constraints? (True/False)', default = False)
    parser.add_argument('--run-compass-likelihood', type=str2bool, help='run Phyllochron with COMPASS likelihood (True/False)', default = False)
    parser.add_argument('--compass-seqerror', type=float, default=0.02,
                        help="sequencing error rate in the COMPASS likelihood; use the value given to COMPASS's --seqerror [0.02, COMPASS's default]")
    parser.add_argument('--compass-assignment', type=str, help='file with COMPASS assignment likelihoods to optimize for')

    args = parser.parse_args(None if sys.argv[1:] else ['-h'])
    if args.mutation_tree is None:
        raise Exception("please provide mutation tree file!")
    if args.t is None and args.run_pp == False:
        raise Exception("please provide timepoint file!")
    if args.i is None and (args.r is None and args.v is None):
        raise Exception("please provide either the binarized character matrix, or the total and variant readcount matrices!")
    
    main(args)
