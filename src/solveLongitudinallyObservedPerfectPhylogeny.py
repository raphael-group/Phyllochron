#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed August 28 2024

@author: Akhil Jakatdar
"""

import gurobipy as gp
import numpy as np
import pandas as pd
import networkx as nx
import itertools
import math
from scipy.stats import betabinom
from scipy.special import gammaln, logsumexp
from collections import defaultdict
import sys


def _remove_duplicate_matrices(matrices):
    """Drop repeated clone trees, keeping the first occurrence."""
    unique, seen = [], set()
    for matrix in matrices:
        key = (matrix.shape, np.asarray(matrix, dtype=int).tobytes())
        if key not in seen:
            seen.add(key)
            unique.append(matrix)
    return unique


def _enumerate_topologies(nmutations):
    """Every rooted tree on the mutations, as a clone tree with one clone per mutation.

    Row 0 is the normal clone; row n + 1 holds mutation n and all of its
    ancestors. There are nmutations ** (nmutations - 1) trees.
    """
    if nmutations == 1:
        undirected = [nx.empty_graph(1)]
    else:
        undirected = [nx.from_prufer_sequence(list(seq))
                      for seq in itertools.product(range(nmutations), repeat=nmutations - 2)]
    trees = []
    for graph in undirected:
        for root in range(nmutations):
            directed = nx.bfs_tree(graph, root)
            profiles = np.zeros((nmutations + 1, nmutations))
            for n in directed.nodes():
                profiles[n + 1, list(nx.ancestors(directed, n) | {n})] = 1
            trees.append(profiles)
    print(f"--brute-force-search: scoring {len(trees)} topologies on {nmutations} mutations", file=sys.stderr)
    return trees


def _spr_neighbours(tree):
    """Clone trees one subtree-prune-and-regraft move away from `tree`.

    A clone's parent is the clone whose mutations are the largest strict subset
    of its own. A move cuts a clone (with its descendants) from its parent and
    attaches it below any clone outside that subtree; every clone keeps the
    mutations it gains. Rows stay in the same order, so the clone count is unchanged.
    """
    rows = [frozenset(np.flatnonzero(np.asarray(r) == 1)) for r in tree]
    n = len(rows)
    parent = []
    for i in range(n):
        best = None
        for j in range(n):
            if j != i and rows[j] < rows[i] and (best is None or len(rows[j]) > len(rows[best])):
                best = j
        parent.append(best)
    gained = [rows[i] - (rows[parent[i]] if parent[i] is not None else frozenset()) for i in range(n)]
    children = defaultdict(list)
    for i in range(n):
        children[parent[i]].append(i)

    def subtree(i):
        nodes, stack = set(), [i]
        while stack:
            u = stack.pop()
            nodes.add(u)
            stack.extend(children[u])
        return nodes

    neighbours = []
    for prune in range(n):
        if parent[prune] is None:
            continue
        below = subtree(prune)
        for regraft in range(n):
            if regraft in below or regraft == parent[prune]:
                continue
            new_parent = list(parent)
            new_parent[prune] = regraft
            new_rows = [None] * n

            def build(i):
                if new_rows[i] is None:
                    above = build(new_parent[i]) if new_parent[i] is not None else frozenset()
                    new_rows[i] = gained[i] | above
                return new_rows[i]

            new_tree = np.zeros_like(np.asarray(tree, dtype=float))
            for i in range(n):
                new_tree[i, sorted(build(i))] = 1
            neighbours.append(new_tree)
    return _remove_duplicate_matrices(neighbours)


def _check_solve_status(model):
    """Fail clearly if Gurobi found no solution; warn if it stopped before proving optimality."""
    if model.SolCount == 0:
        raise RuntimeError(f"Gurobi found no feasible solution (status {model.Status}); "
                           "increase --time-limit or check the inputs.")
    if model.Status != gp.GRB.OPTIMAL:
        print(f"[WARNING] Gurobi stopped with status {model.Status} before proving optimality "
              f"(MIP gap {model.MIPGap:.3g}). The solution written is the best found, not necessarily optimal.",
              file=sys.stderr)


class solveLongitudinallyObservedPerfectPhylogeny():

    def __init__(self, mutation_tree, timepoints = None, df_character_matrix = None, df_total_readcounts = None, df_variant_readcounts = None, snp_list = [],
                 fp = None, fn = None, ado_precision = 15, z = None, threshold = 1, threads = 1, timelimit = 1800, verbose = True, prefix=None, run_pp = False, brute_force = False, use_COMPASS_likelihood = False, compass_assignment=None,
                 mip_gap = None, spr_search = False, spr_max_iter = 10, longitudinal_rule = 'theorem'):

        self.mutation_tree = mutation_tree
        self.prefix = prefix

        if longitudinal_rule not in ('theorem', 'definitions'):
            raise ValueError(f"longitudinal_rule must be 'theorem' or 'definitions', got {longitudinal_rule!r}")
        self.longitudinal_rule = longitudinal_rule
        self.mip_gap = mip_gap
        self.spr_search = spr_search
        self.spr_max_iter = spr_max_iter

        self.df_character_matrix = df_character_matrix
        self.timepoints = timepoints
        self.ntimepoints = int(max(self.timepoints) + 1)
        self.timepoint_cell_map = defaultdict(list)
        
        self.sample_threshold = np.bincount(timepoints).tolist()
        
        for i in range(len(self.timepoints)):
            self.timepoint_cell_map[self.timepoints[i]].append(i)

        # read count matrices
        self.df_total_readcounts = df_total_readcounts        
        self.df_variant_readcounts = df_variant_readcounts        

        if df_character_matrix is not None:
            self.mutation_list = list(df_character_matrix.columns)
            self.ncells = len(self.df_character_matrix)
            self.nmutations = len(self.df_character_matrix.columns)
        else:
            self.mutation_list = list(df_total_readcounts.columns)
            self.ncells = len(self.df_total_readcounts)
            self.nmutations = len(self.df_total_readcounts.columns)

        self.fp = fp
        self.fn = fn
        if z is None:
            self.z = mutation_tree.shape[0]
            self.nclones = mutation_tree.shape[0]
            self.iscloneConstrained = False
        else:
            self.z = z
            self.iscloneConstrained = True
        

        self.threshold = threshold
        self.run_pp = run_pp
        self.brute_force = brute_force
        self.use_COMPASS_likelihood = use_COMPASS_likelihood
        
        self.compass_assignment = None
        if compass_assignment is not None:
            self.compass_assignment = compass_assignment
        
        if df_total_readcounts is not None:
            self.df_total_readcounts = df_total_readcounts
            self.cell_list = list(df_total_readcounts.index)
            self.mutation_list = list(df_total_readcounts.columns)
            bb_alpha = fp * ado_precision
            bb_beta = (1 - fp) * ado_precision
            coeff_mat = np.zeros((self.ncells, self.nmutations))
            for cell_idx, cell in enumerate(self.cell_list):
                for mut_idx, mutation in enumerate(self.mutation_list):
                    total_reads = df_total_readcounts.loc[cell][mutation]
                    variant_reads = df_variant_readcounts.loc[cell][mutation]

                    if self.use_COMPASS_likelihood:
                        coeff = solveLongitudinallyObservedPerfectPhylogeny.compute_SNV_loglikelihoods(1, 1, total_reads - variant_reads,  variant_reads, cell_idx, 0.01, 0.01, 1)[0][0] - solveLongitudinallyObservedPerfectPhylogeny.compute_SNV_loglikelihoods(2, 0, total_reads - variant_reads,  variant_reads, cell_idx, 0.01, 0.01, 1)[0][0]
                        coeff_mat[cell_idx, mut_idx] = coeff
                        if not np.isfinite(coeff):
                            print(f"[WARNING] non-finite COMPASS log-likelihood for cell {cell}, mutation {mutation} "
                                  f"({variant_reads} variant of {total_reads} reads)", file=sys.stderr)
                    else:
                        if total_reads > 0:
                            coeff = betabinom.logpmf(variant_reads, total_reads,1,1) - betabinom.logpmf(variant_reads, total_reads, bb_alpha, bb_beta)
                            coeff_mat[cell_idx, mut_idx] = coeff
                    
            self.coeff_mat = coeff_mat                    
        else:
            self.coeff_mat = None


        
        # gurobi parameters
        self.threads = threads
        self.worklimit = timelimit
        self.verbose = verbose
        self.run_pp = run_pp
        
        # log-likelihood ratio (mutated vs. not) for an observed 1 and an observed 0
        # P(1|mut) = 1-fn, P(1|not) = fp, P(0|mut) = fn, P(0|not) = 1-fp
        self.fpweight = np.log(1 - fn) - np.log(fp)
        self.fnweight = np.log(fn) - np.log(1 - fp)
        
        # solution
        self.solve_statuses = []  # Gurobi status of every MILP solved (gp.GRB.OPTIMAL == 2)
        self.solB = None
        self.solT_cell = None
        self.solT_mut = None

    def _min_cells(self, t):
        """Cells a clone needs in sample t to count as present (threshold != 1).

        ceil(threshold * cells in t); the 1e-9 absorbs rounding, e.g.
        0.05 * 100 = 5.000000000000001. threshold == 1 is handled separately and
        means at least one cell.
        """
        return math.ceil(self.threshold * self.sample_threshold[t] - 1e-9)

    def _likelihood_matrix(self, tree, nclones):
        """L[r, i]: log-likelihood ratio of assigning cell i to clone r of `tree`."""
        ncells = int(self.ncells)
        L = np.zeros((nclones, ncells))
        if self.coeff_mat is not None:
            for cell in range(ncells):
                for r in range(nclones):
                    if self.compass_assignment is not None:
                        L[r][cell] = np.log(max(1e-50, self.compass_assignment[cell, r]))
                    else:
                        L[r][cell] = np.dot(self.coeff_mat[cell], tree[r])
        else:
            for cell in range(ncells):
                zero_elem = np.where(self.df_character_matrix.values[cell] == 0, 1, 0)
                one_elem = np.where(self.df_character_matrix.values[cell] == 1, 1, 0)
                for r in range(nclones):
                    L[r][cell] = self.fnweight * np.dot(zero_elem, tree[r]) + self.fpweight * np.dot(one_elem, tree[r])
        return L

    def _solve_fixed_tree(self, tree, start=None):
        """Solve the MILP for one clone tree (rows = clones, columns = mutations).

        Returns (objective, solution), where solution holds the b, tau and tau_pred values.
        `start` is an earlier solution used as a warm start when it has the same shape.
        """
        ntimepoints = int(self.ntimepoints)
        ncells = int(self.ncells)
        nclones = tree.shape[0]
        if self.compass_assignment is not None:
            nclones = self.compass_assignment.shape[1]

        L = self._likelihood_matrix(tree, nclones)

        # pred_dict[r]: the clones whose mutations clone r contains (its possible
        # ancestors), nearest first
        pred_dict = defaultdict(list)
        for r in range(nclones):
            for r2 in range(nclones):
                if r != r2:
                    if np.all(tree[r][tree[r2] == 1] == 1):
                        distance = np.linalg.norm(tree[r2] - tree[r], ord=1)
                        pred_dict[r].append((r2, distance))

        for k in pred_dict.keys():
            pred_dict[k] = [x[0] for x in sorted(pred_dict[k], key=lambda x: x[1])]

        model = gp.Model('solveLongitudinallyObservedPerfectPhylogeny')
        model.setParam('TimeLimit', self.worklimit)

        b = model.addVars(ncells, nclones, vtype=gp.GRB.BINARY, name='b')
        tau = model.addVars(nclones, ntimepoints + 1, vtype=gp.GRB.BINARY, name='tau')
        tau_pres = model.addVars(nclones, vtype=gp.GRB.BINARY, name='tau_pres')
        tau_pred  = model.addVars(nclones, ntimepoints + 1, vtype=gp.GRB.BINARY, name='tau_pred')
        gamma = model.addVars(nclones, nclones, vtype=gp.GRB.BINARY, name='gamma')

        # Warm start: the previous tree's solution if it has the same shape,
        # otherwise every cell in the normal clone.
        if start is not None and start["b"].shape == (ncells, nclones):
            for i in range(ncells):
                for j in range(nclones):
                    b[i,j].Start = start["b"][i,j]
            for t in range(ntimepoints):
                for j in range(nclones):
                    tau[j,t + 1].Start = start["tau"][j,t + 1]
                    tau_pred[j,t + 1].Start = start["tau_pred"][j,t + 1]
        else:
            for i in range(ncells):
                b[i,0].Start = 1
                for j in range(1,nclones):
                    b[i,j].Start = 0

            for j in range(nclones):
                tau[j,0].Start = 0
                tau_pred[j,0].Start = 0

            for t in range(ntimepoints):
                tau[0,t + 1].Start = 1
                tau_pred[0,t + 1].Start = 1

                for j in range(1,nclones):
                    tau[j,t + 1].Start = 0
                    tau_pred[j,t + 1].Start = 0

        for i in range(ncells):
            assignment_cons = gp.LinExpr()
            for j in range(nclones):
                assignment_cons += b[i,j]
                model.addConstr(tau[j,0] == 0)
                model.addConstr(tau_pred[j,0] == 0)

            model.addConstr(assignment_cons == 1)

        for t in range(ntimepoints):
            for j in range(nclones):
                c_t_sum = gp.LinExpr()
                for cell in self.timepoint_cell_map[t]:
                    c_t_sum += b[cell,j]
                if self.threshold == 1:
                    model.addConstr(c_t_sum >= tau[j,t + 1])
                else:
                    model.addConstr(c_t_sum >= self._min_cells(t) * tau[j,t + 1])

        for j in range(nclones):
            pres_bound = gp.LinExpr()
            for t in range(ntimepoints):
                u_bound = gp.LinExpr()
                for i in self.timepoint_cell_map[t]:
                    u_bound += b[i,j]
                    pres_bound += b[i,j]
                    # tau_pres is clone j present
                    model.addConstr(tau[j,t+1] >= b[i,j])
                    model.addConstr(tau_pres[j] >= b[i,j])
                model.addConstr(tau[j,t + 1] <= u_bound)
            model.addConstr(tau_pres[j] <= pres_bound)

        if self.iscloneConstrained == True:
            pres_sum = gp.LinExpr()
            for j in range(nclones):
                pres_sum += tau_pres[j]
            model.addConstr(pres_sum == int(self.z))

        if self.run_pp == False:
            # Permanent extinction condition
            # tau[j,t] indicates if clone j is present at time t
            for t1 in range(ntimepoints - 2):
                for t2 in range(t1 + 1, ntimepoints - 1):
                    for t3 in range(t2 + 1, ntimepoints):
                        for j in range(nclones):
                            model.addConstr(tau[j,t1 + 1] + (1 - tau[j,t2 + 1]) + tau[j,t3 + 1] <= 2)

            # tau_pred[j,t]: is clone j's nearest present ancestor present at time t
            for t in range(ntimepoints):
                for j in range(nclones):
                    pred_cons = gp.LinExpr()
                    for pred in pred_dict[j]:
                        model.addConstr(tau_pred[j,t + 1] <= tau[pred,t + 1] + (1 - gamma[j, pred]))
                        model.addConstr(tau_pred[j,t + 1] >= tau[pred,t + 1] - (1-gamma[j, pred]))

                        pred_cons += tau[pred,t + 1]
                    model.addConstr(tau_pred[j,t + 1] <= pred_cons)

            # gamma construction
            for i in range(nclones):
                for j in range(nclones):
                    if j not in pred_dict[i]:
                        model.addConstr(gamma[i,j] == 0)

            for i in range(nclones):
                gamma_cons = gp.LinExpr()
                presence_cons = gp.LinExpr()
                for j in pred_dict[i]:
                    gamma_cons += gamma[i,j]
                    presence_cons += tau_pres[j]
                    model.addConstr(gamma[i,j] <= tau_pres[j])

                model.addConstr(gamma_cons <= presence_cons)
                for j in pred_dict[i]:
                    model.addConstr(gamma_cons >= tau_pres[j])

                for k in range(len(pred_dict[i])):
                    for k_prime in range(0, k):
                        model.addConstr(gamma[i,pred_dict[i][k]] <= 1 - tau_pres[pred_dict[i][k_prime]])

            # A clone's first timepoint must fall within its nearest present
            # ancestor's lifespan. 'theorem' (Theorem 4.2, the default) requires
            # first(child) <= last(ancestor); 'definitions' (the preprint's
            # definitions and printed MILP) also allows first(child) = last(ancestor) + 1.
            child_start_offset = 0 if self.longitudinal_rule == 'theorem' else 1
            for t1 in range(ntimepoints - 1):
                for t2 in range(t1, ntimepoints - 1):
                    for j in range(nclones):
                        model.addConstr(tau[j, t1 + 1] + (1 - tau_pred[j, t2 + 1]) + tau_pred[j, t2 + 2] <= 2)
                        if t2 >= t1 + child_start_offset:
                            model.addConstr(tau_pred[j, t1 + 1] + (1 - tau_pred[j, t1 + 2]) + (1 - tau[j, t2 + 1]) + tau[j, t2 + 2] <= 3)
        obj_sum = gp.LinExpr()

        for i in range(ncells):
            for j in range(nclones):
                obj_sum += L[j, i] * b[i,j]

        model.setObjective(obj_sum, gp.GRB.MAXIMIZE)

        model.setParam(gp.GRB.Param.Threads, self.threads)
        model.setParam(gp.GRB.Param.Method, 4)

        model.setParam(gp.GRB.Param.FeasibilityTol, 1e-6)
        model.setParam(gp.GRB.Param.IntFeasTol, 1e-6)
        model.setParam(gp.GRB.Param.OptimalityTol, 1e-6)
        if self.mip_gap is not None:
            model.setParam(gp.GRB.Param.MIPGap, self.mip_gap)

        model.optimize()
        _check_solve_status(model)
        self.solve_statuses.append(model.Status)
        solb = np.rint(np.reshape(list(model.getAttr('x', b).values()), (ncells, nclones)))
        soltau = np.rint(np.reshape(list(model.getAttr('x', tau).values()), (nclones, ntimepoints + 1)))
        soltaupred = np.rint(np.reshape(list(model.getAttr('x', tau_pred).values()), (nclones, ntimepoints + 1)))

        return model.ObjVal, {"b": solb, "tau": soltau, "tau_pred": soltaupred}

    def solveML_LA(self):
        ncells = int(self.ncells)

        searching = self.brute_force or self.spr_search
        if searching and self.compass_assignment is not None:
            raise ValueError("--brute-force-search and --spr-search can't be combined with "
                             "--compass-assignment, whose likelihoods belong to the input tree's clones")

        # Trees to score: the input tree, plus every enumerated topology for
        # --brute-force-search.
        candidates = [np.asarray(self.mutation_tree)]
        if self.brute_force:
            candidates += _enumerate_topologies(int(self.nmutations))
        candidates = _remove_duplicate_matrices(candidates)

        prev_solution = None
        best = None  # (objective, solution, tree)
        for tree in candidates:
            obj, sol = self._solve_fixed_tree(tree, start=prev_solution)
            prev_solution = sol
            if best is None or obj > best[0]:
                best = (obj, sol, tree)

        # --spr-search: hill-climb from the best tree so far. Score every 1-SPR
        # neighbour, move to the best one while it improves the likelihood, and
        # stop after spr_max_iter moves.
        if self.spr_search:
            current = best
            for iteration in range(self.spr_max_iter):
                improved = None
                for tree in _spr_neighbours(current[2]):
                    obj, sol = self._solve_fixed_tree(tree, start=prev_solution)
                    prev_solution = sol
                    if obj > (improved[0] if improved is not None else current[0]) + 1e-6:
                        improved = (obj, sol, tree)
                if improved is None:
                    break
                current = improved
                print(f"SPR move {iteration + 1}: log-likelihood {current[0]:.4f}", file=sys.stderr)
            if current[0] > best[0]:
                best = current

        max_likelihood, best_solution, best_mutation_tree = best
        best_solb = best_solution["b"]
        self.likelihood = max_likelihood
        self.best_mutation_tree = best_mutation_tree
        nclones = best_solb.shape[1]

        if searching and self.prefix is not None:
            pd.DataFrame(best_mutation_tree.astype(int), columns=self.mutation_list).to_csv(
                f'{self.prefix}_selected_mutation_tree.csv', sep='\t', index=False)

        sol = np.zeros((self.ncells, self.nmutations))
        for i in range(ncells):
            for j in range(nclones):
                if best_solb[i,j] > 0:
                    sol[i] = best_mutation_tree[j]
        if self.df_character_matrix is not None:
            df_solb = pd.DataFrame(sol, index = self.df_character_matrix.index, columns = self.df_character_matrix.columns, dtype=int)
        else:
            df_solb = pd.DataFrame(sol, index = self.df_total_readcounts.index, columns = self.df_total_readcounts.columns, dtype=int)

        self.solB = df_solb
        self.solT_mut, self.solT_cell = solveLongitudinallyObservedPerfectPhylogeny.generate_perfect_phylogeny(df_solb, self.prefix, self.timepoints)

        return

    def writeSolution(self, fname):
        if self.solB is not None:
            self.solB.to_csv(fname)
    
    @staticmethod
    def expand_multi_state_to_binary(df_multistate):

        ncells = len(df_multistate)
        binarized_mat = None
        binary_col_dict = {}
        for column in df_multistate.columns:
            max_state = df_multistate[column].max()
            for s in range(1, max_state+1):
                state_col = np.zeros((ncells))
                if s == 1:
                    state_col[df_multistate[column] > 0] = 1
                else:
                    state_col[df_multistate[column] == s] = 1

                binary_col_dict[f'{column}_{s}'] = state_col

        df_binary = pd.DataFrame(binary_col_dict, index = df_multistate.index, dtype=int)
        return df_binary    
    
    @staticmethod
    def generate_perfect_phylogeny(df_binary, prefix, timepoints):
        
        s = []
        t = []

        clone_prev = defaultdict()
        
        
        solT_mut = nx.DiGraph()
        solT_mut.add_node('root')

        solT_cell = nx.DiGraph()
        solT_cell.add_node('root')

        df_binary = df_binary[df_binary.sum().sort_values(ascending=False).index]    
        
        mapped_mutations = {}
        idx = 1
        for col in sorted(df_binary.columns):
            mapped_mutations[col] = idx
            idx += 1
        mapped_mutations["root"] = 0


        curr_mapping = 0
        # timepoints is positional; cell labels need not be 0..n-1
        for cell_pos, (cell_id, row) in enumerate(df_binary.iterrows()):
            if cell_id == 'root':
                continue

            curr_node = 'root'
            for idx, column in enumerate(df_binary.columns[row.values == 1]):
                if column not in mapped_mutations:
                    mapped_mutations[column] = curr_mapping
                    curr_mapping += 1
                if curr_node not in mapped_mutations:
                    mapped_mutations[curr_node] = curr_mapping
                    curr_mapping += 1


                if column in solT_mut[curr_node]:
                    curr_node = column

                else:
                    if column in solT_mut.nodes:
                        raise NameError(f'{column} is being repeated')
                    solT_mut.add_edge(curr_node, column)
                    

                    s.append(mapped_mutations[curr_node])
                    t.append(mapped_mutations[column])



                    solT_cell.add_edge(curr_node, column)
                    curr_node = column
            
            solT_cell.add_edge(curr_node, cell_id)
            if mapped_mutations[curr_node] not in clone_prev.keys():
                clone_prev[mapped_mutations[curr_node]] = defaultdict(int)
            clone_prev[mapped_mutations[curr_node]][timepoints[cell_pos]] += 1
        
        df_clone_prev = pd.DataFrame.from_dict(clone_prev, orient="index")
        timepoint = []
        clone_id = []
        clone_prev = []
        for i in range(len(mapped_mutations.keys())):
            for j in df_clone_prev.columns:
                timepoint.append(j)
                if i not in df_clone_prev.index:
                    clone_prev.append(0)
                else:
                    clone_prev.append(df_clone_prev.at[i,j])

                clone_id.append(i)

        df_edges = pd.DataFrame({"source": s, "target": t}).drop_duplicates()
        df_edges.to_csv(f'{prefix}_tree_edges.csv', index=False)
        df_prev = pd.DataFrame({"timepoint": timepoint, "clone_id": clone_id, "clonal_prev": clone_prev}) 

        df_prev.to_csv(f'{prefix}_clone_prev.csv', index=False)

        return solT_mut, solT_cell
	
    @staticmethod
    def compute_SNV_loglikelihoods(c_ref, c_alt, r, v, locus, dropout_rate_ref, dropout_rate_alt, n_cells):
        def log_n_choose_k(n, k):
            return gammaln(n + 1) - (gammaln(k + 1) + gammaln(n - k + 1))
        # If homozygous, the copy number of the only allele is irrelevant for the allelic proportion
        if (c_ref==0):
            c_alt=1
        elif (c_alt==0):
            c_ref==1


        discretized_dropout_rate_ref = round(dropout_rate_ref * 1000)
        discretized_dropout_rate_alt = round(dropout_rate_alt * 1000)
        

        dropout_rate_ref = discretized_dropout_rate_ref / 1000.0
        dropout_rate_alt = discretized_dropout_rate_alt / 1000.0

        likelihood_alleles_cells = [[] for _ in range((c_ref + 1) * (c_alt + 1) - 1)]
        dropoutscores = [0.0] * n_cells

        idx = 0
        for k in range(c_ref):
            for l in range(c_alt + 1):
                if k == 0 and l == 0:
                    continue
                            
                seq_error_rates = [0.0] * n_cells
                eps1 = 0.02 
                eps2 = 0.06
                omega = 50 if k == 0 or l == 0 else 8
                

                f = (1.0 * l / (k + l)) * (1 - eps2) + (1.0 * k / (k + l)) * eps1

                for j in range(n_cells):
                    ref_count = r
                    alt_count = v
                    likelihood_dropout = (gammaln(alt_count + omega * f) + 
                                          gammaln(ref_count + omega * (1 - f)) - 
                                          gammaln(alt_count + ref_count + omega) - 
                                          gammaln(omega * f) - 
                                          gammaln(omega * (1 - f)) + 
                                          gammaln(omega))
                    dropoutscores[j] = likelihood_dropout


                likelihood_alleles_cells[idx] = [0.0] * n_cells
                dropout_prob = (log_n_choose_k(c_ref, k) + log_n_choose_k(c_alt, l) + 
                                (c_ref - k) * np.log(dropout_rate_ref) + 
                                k * np.log(1 - dropout_rate_ref) + 
                                (c_alt - l) * np.log(dropout_rate_alt) + 
                                l * np.log(1 - dropout_rate_alt))
                all_dropout_prob = (dropout_rate_ref ** c_ref) * (dropout_rate_alt ** c_alt)
                dropout_prob -= np.log(1 - all_dropout_prob)

                for j in range(n_cells):
                    likelihood_alleles_cells[idx][j] = dropoutscores[j] + dropout_prob

                idx += 1
                
        if c_alt == 0:
            scores_cells = logsumexp(likelihood_alleles_cells[:-1], axis=0)
        else:
            scores_cells = logsumexp(likelihood_alleles_cells[:-2], axis=0)

        dropoutsref = [0.0] * n_cells
        dropoutsalt = [0.0] * n_cells

        idx = 0
        for k in range(c_ref):
            for l in range(c_alt + 1):
                if k == 0 and l == 0:
                    continue

                for j in range(n_cells):
                    config_prob = np.exp(likelihood_alleles_cells[idx][j] - scores_cells[j])
                    dropoutsref[j] += (c_ref - k) * config_prob
                    dropoutsalt[j] += (c_alt - l) * config_prob

                idx += 1

        return scores_cells, dropoutsref, dropoutsalt
    
    def writeDOT(self, dot_file, withcells=True):
        if withcells is True:
            writeTree = self.solT_cell
        else:
            writeTree = self.solT_mut
        
        with open(dot_file, 'w') as output:

            output.write(f'digraph N {{\n')
            output.write(f"\toverlap=\"false\"\n")
            output.write(f"\trankdir=\"TB\"\n")

            idx_dict = {}
            idx = 0
            if writeTree is not None:
                for node in writeTree.nodes:
                    idx_dict[node] = idx
                    output.write(f'\t{idx} [label=\"{node}\", style=\"bold\"];\n')
                    idx += 1

                for edge in writeTree.edges:
                    output.write(f"\t{idx_dict[edge[0]]} -> {idx_dict[edge[1]]} [style=\"bold\"];\n")

            output.write(f'}}')
