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
from itertools import combinations
from scipy.stats import betabinom
from scipy.special import gammaln, logsumexp
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import ete3
import sys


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
                 fp = None, fn = None, ado_precision = 15, z = None, threshold = 1, threads = 1, timelimit = 1800, verbose = True, prefix=None, run_pp = False, brute_force = False, use_COMPASS_likelihood = False, compass_assignment=None):
        
        self.mutation_tree = mutation_tree
        
        if prefix is not None:
            self.prefix = prefix

        self.df_character_matrix = df_character_matrix
        self.timepoints = timepoints
        self.ntimepoints = int(max(self.timepoints) + 1)
        self.timepoint_cell_map = defaultdict(list)
        
        self.sample_threshold = np.bincount(timepoints).tolist()
        
        for i in range(len(self.timepoints)):
            self.timepoint_cell_map[self.timepoints[i]].append(i)

        count = 0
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
            omega = 8           
            coeff_mat = np.zeros((self.ncells, self.nmutations))
            for cell_idx, cell in enumerate(self.cell_list):
                for mut_idx, mutation in enumerate(self.mutation_list):
                    total_reads = df_total_readcounts.loc[cell][mutation]
                    variant_reads = df_variant_readcounts.loc[cell][mutation]

                    if self.use_COMPASS_likelihood:
                        coeff = solveLongitudinallyObservedPerfectPhylogeny.compute_SNV_loglikelihoods(1, 1, total_reads - variant_reads,  variant_reads, cell_idx, 0.01, 0.01, 1)[0][0] - solveLongitudinallyObservedPerfectPhylogeny.compute_SNV_loglikelihoods(2, 0, total_reads - variant_reads,  variant_reads, cell_idx, 0.01, 0.01, 1)[0][0]
                        coeff_mat[cell_idx, mut_idx] = coeff
                        if np.isfinite(coeff) == False:
                            print(variant_reads, total_reads, coeff)
                        """
                        if total_reads > 0:
                            f = (variant_reads/total_reads) * (1-0.001) + ((total_reads-variant_reads)/total_reads) * 0.001
                            alpha = f * omega
                            beta = (1 - f) * omega

                            # Null model: no mutation (f=0)

                            log_prob_variant = betabinom.logpmf(variant_reads, total_reads, alpha, beta)
                            log_prob_null = betabinom.logpmf(variant_reads, total_reads, 1, 1)
                            
                            coeff = log_prob_null - log_prob_variant 
                            print(f, log_prob_variant, log_prob_null, variant_reads, total_reads)
                            print(coeff)
                            coeff_mat[cell_idx, mut_idx] = coeff
                        """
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
        # self.B = np.zeros((self.ncells, self.nmutations))
        self.solB = None
        self.solT_cell = None
        self.solT_mut = None

    @staticmethod
    def process_mutation_tree(mutation_tree, params):
        # Unpack parameters
        nclones, ncells, ntimepoints, self = params
        L = np.zeros((nclones, ncells))
        
        nmutations = nclones - 1
        # Calculate likelihoods
        if self.coeff_mat is not None:
            for r in range(nclones):
                for cell in range(ncells):
                    if self.compass_assignment is not None:
                        L[r][cell] = np.log(max(1e-50, self.compass_assignment[cell,r]))
                    else:
                        L[r][cell] = np.dot(self.coeff_mat[cell], mutation_tree[r])
        else:
            for cell in range(ncells):
                for r in range(nclones):
                    zero_elem = np.where(self.df_character_matrix.values[cell] == 0, 1, 0)
                    one_elem = np.where(self.df_character_matrix.values[cell] == 1, 1, 0)
                    L[r][cell] = self.fnweight * np.dot(zero_elem, mutation_tree[r]) + self.fpweight * np.dot(one_elem, mutation_tree[r])



        # Create the optimization model
        model = gp.Model('solveLongitudinallyObservedPerfectPhylogeny')
        model.setParam('TimeLimit', self.worklimit)

        # Decision variables
        b = model.addVars(ncells, nclones, vtype=gp.GRB.BINARY, name='b')
        tau = model.addVars(nclones, ntimepoints, vtype=gp.GRB.BINARY, name='tau')
        tau_pres = model.addVars(nclones, vtype=gp.GRB.BINARY, name='tau_pres')
        tau_pred = model.addVars(nclones, ntimepoints, vtype=gp.GRB.BINARY, name='tau_pred')

        for i in range(ncells):
            b[i, 0].Start = 1
            for j in range(1, nclones):
                b[i, j].Start = 0
        for t in range(ntimepoints):
            tau[0, t].Start = 1
            tau_pred[0, t].Start = 1
            for j in range(1, nclones):
                tau[j, t].Start = 0
                tau_pred[j, t].Start = 0

        # Add constraints
        # (The constraints remain unchanged and should be added here)

        # Set objective
        obj_sum = gp.LinExpr()
        for i in range(ncells):
            for j in range(nclones):
                obj_sum += L[j, i] * b[i, j]
        
        model.setObjective(obj_sum, gp.GRB.MAXIMIZE)

        # Optimization settings
        model.setParam(gp.GRB.Param.Threads, self.threads)
        model.setParam(gp.GRB.Param.Method, 4)
        model.setParam(gp.GRB.Param.FeasibilityTol, 1e-6)
        model.setParam(gp.GRB.Param.IntFeasTol, 1e-6)
        model.setParam(gp.GRB.Param.OptimalityTol, 1e-6)

        model.optimize()
        _check_solve_status(model)

        solb = np.rint(np.reshape(model.getAttr('x', b).values(), (ncells, nclones)))
        soltau = np.rint(np.reshape(model.getAttr('x', tau).values(), (nclones, ntimepoints)))
        soltaupred = np.rint(np.reshape(model.getAttr('x', tau_pred).values(), (nclones, ntimepoints)))

        return model.ObjVal, {"b": solb, "tau": soltau, "tau_pred": soltaupred}, mutation_tree


    def solveML_LA(self):


        def make_all_trees(nodes):
            # generate all pairwise combinations of nodes
            edges =  [a for a in itertools.product(range(nodes), range(nodes))]

            # use sets to lose..
            # ..symmetric edges: (0,1), (1,0) => keep only (0,1) 
            edges = list(set([tuple(set(e)) for e in edges]))
            # ..and self-loops: (0,0)
            edges = [e for e in edges if len(e)>1]

            trees = []
            # generate all graphs that have nodes-1 edges
            for o in itertools.combinations(edges, nodes-1):
                #make sure that all nodes are in the edgelist:
                flattened = [item for sublist in o for item in sublist]

                if len(set(flattened)) == nodes:
                    G = nx.Graph()
                    G.add_edges_from(o)
                    # make sure all nodes are connected
                    if len(list(nx.connected_components(G)))==1:
                        trees.append(G)

            return trees

        def direct_edges(G, s):
            directed_G = nx.DiGraph()
            for u, v in nx.bfs_edges(G, s):
                directed_G.add_edge(u, v)
            return directed_G


        ntimepoints = int(self.ntimepoints)
        nmutations = int(self.nmutations)
        ncells = int(self.ncells)
        nclones = self.mutation_tree.shape[0]

        if self.compass_assignment is not None:
            nclones = self.compass_assignment.shape[1]

               
        mutation_trees = []
        if self.brute_force == True:
            vertices = range(nclones - 1)
            #topologies = [nx.DiGraph(edges) for edges in combinations(combinations(vertices, 2), nclones - 2) if nx.is_tree(nx.DiGraph(edges))]
            #topologies = [tree for tree in topologies if all(tree.in_degree(n) <= 1 for n in tree.nodes)]
            topologies = make_all_trees(nclones - 1)
            all_topologies = []
            for t in topologies:
                for n in t.nodes():
                    all_topologies.append(direct_edges(t, n))
            all_topologies = [tree for tree in all_topologies if max(dict(tree.out_degree()).values()) == 2]
            for top in all_topologies:
                profiles = np.zeros((nclones, nmutations))
                for n in top.nodes():
                   predecessors = set(nx.ancestors(top, n)).union(set([n]))  # Use a set for faster lookup
                   profiles[n+1] =  [1 if i in predecessors else 0 for i in range(nmutations)]
                mutation_trees.append(profiles)            
            
        else:
            mutation_trees.append(self.mutation_tree)
        
        AML99_tree = nx.DiGraph()
        #AML99_tree.add_edges_from([(0,3), (3,1), (1,2), (1,6), (6,7), (7,8), (6,4), (6,5)])
        #AML99_tree.add_edges_from([(0,2), (2,1), (2,3), (3,6), (6,4), (2,5)])

        #AML99_tree.add_edges_from([(4,2), (4,3), (2,1), (2,0)])


        def generate_perfect_phylogeny_matrix(graph):
            root = [node for node, indegree in graph.in_degree() if indegree == 0][0]
            normal_profile = np.zeros(len(graph.nodes()) - 1)
            profiles = [normal_profile]
            def rec_generation(curr_node, curr_profile, profiles):
                profiles.append(curr_profile)
                for child in list(graph.successors(curr_node)):
                    new_profile = curr_profile.copy()
                    new_profile[int(child)] = 1
                    rec_generation(child, new_profile, profiles)
                    
            f_profile = normal_profile.copy()
            #f_profile[int(root)] = 1
            rec_generation(root, f_profile, profiles)
            matrix = np.array(profiles)
            return matrix

        def get_subtree_nodes(graph, node):
            return nx.descendants(graph, node) | {node}

        # Remove the subtree
        def get_nodes_with_outdegree_to_node(G, n):
            nodes = []
            for node in G.nodes():
                if G.has_edge(node, n):
                    nodes.append(node)
            return list(nodes)[0]

        def perform_spr(graph, prune_node, regraft_node):
            subtree_nodes = get_subtree_nodes(graph, prune_node)
            new_graph = graph.copy()
            
            
            par = get_nodes_with_outdegree_to_node(new_graph, prune_node)
            new_graph.remove_edge(par, prune_node)
            new_graph.add_edge(regraft_node, prune_node)


            return new_graph

        def generate_all_spr_trees(graph):
            spr_trees = []
            nodes = list(graph.nodes())

            for prune_node in nodes:
                if prune_node != "root":
                    for regraft_node in nodes:
                        if prune_node != regraft_node:
                            if regraft_node not in get_subtree_nodes(graph, prune_node):
                                new_tree = perform_spr(graph, prune_node, regraft_node)
                                
                                spr_trees.append(generate_perfect_phylogeny_matrix(new_tree))
                
            return spr_trees
        
        def ppm_to_tree(matrix):
            matrix = np.unique(matrix, axis=0)
            matrix = matrix[np.argsort(np.sum(matrix == 1, axis=1))]
            root = ete3.Tree()
            ancestral_chars = [c for c in range(matrix.shape[1]) if sum(matrix[:,c]) == 0]
            poset = []
            init_len = len(ancestral_chars)

            while len(ancestral_chars) < matrix.shape[1]:
                for char in range(matrix.shape[1]):
                    if char not in ancestral_chars:
                        for row in range(matrix.shape[0]):
                            if matrix[row, char] == 1:
                                if all([matrix[row, c] == 0 for c in range(matrix.shape[1]) if c != char and c not in ancestral_chars]):
                                    all_anc = [c for c in ancestral_chars if matrix[row,c] == 1]
                                    if len(all_anc) == 0:
                                        d_anc = root
                                    else:
                                        d_anc = root.search_nodes(name=str(all_anc[-1]))[0]
                                    
                                    nchild = d_anc.add_child(name=str(char))
                                    poset.append(char)
                                    ancestral_chars.append(char)
                                    break
                
                if len(ancestral_chars) == init_len:
                    for char in range(matrix.shape[1]):
                        if char not in ancestral_chars:
                            for row in range(matrix.shape[0]):
                                if matrix[row, char] == 1:
                                    all_anc = [c for c in ancestral_chars if matrix[row,c] == 1]
                                    if len(all_anc) == 0:
                                        d_anc = root
                                    else:
                                        d_anc = root.search_nodes(name=str(all_anc[-1]))[0]

                                    nchild = d_anc.add_child(name=str(char))
                                    poset.append(char)
                                    ancestral_chars.append(char)
                                    break
                
                init_len = len(ancestral_chars)

            return root
        


        def generate_all_spr_trees_sim(graph):
            spr_trees = []
            nodes = list(graph.nodes())

            for prune_node in nodes:
                for regraft_node in nodes:
                    if prune_node != regraft_node:
                        if regraft_node not in get_subtree_nodes(graph, prune_node):
                            new_tree = perform_spr(graph, prune_node, regraft_node)
                            spr_trees.append(generate_perfect_phylogeny_matrix(new_tree))
                
            return spr_trees
        


        # Function to recursively add nodes and edges to the NetworkX tree
        nx_tree = nx.DiGraph()
        def ete_to_nx(ete_node, parent=None):

            # Add the current node
            # If there's a parent, add an edge
            if parent is not None:
                if parent == "":
                 nx_tree.add_edge("root", ete_node.name)
                else:
                    nx_tree.add_edge(parent, ete_node.name)
            # Recursively process child nodes
            for child in ete_node.children:
                ete_to_nx(child, ete_node.name)
            
        def remove_duplicate_matrices(matrix_list):
            """
            Removes duplicate numpy matrices from a list.
            
            Args:
                matrix_list (list): A list of numpy matrices.

            Returns:
                list: A list with duplicates removed.
            """
            unique_matrices = []
            seen = set()
            
            for matrix in matrix_list:
                # Convert matrix to a tuple of tuples for hashable comparison
                matrix_tuple = tuple(map(tuple, matrix))
                if matrix_tuple not in seen:
                    seen.add(matrix_tuple)
                    unique_matrices.append(matrix)
            
            return unique_matrices
        
        #original_matrix = generate_perfect_phylogeny_matrix(AML99_tree)
        ete3_tree = ppm_to_tree(mutation_trees[0])
        ete_to_nx(ete3_tree)
        spr_trees = generate_all_spr_trees_sim(nx_tree)
        
        max_likelihood = -np.inf
        best_solb = None
        best_mutation_tree = None
        prev_solution = None

        mutation_tree = mutation_trees[0]
        mutation_trees = [mutation_tree] #+ spr_trees

        mutation_trees = remove_duplicate_matrices(mutation_trees)
        compass_flag = False
        #if compass_flag == False:
            #compass_clones = pd.read_csv(f"../threshold_sweep/Phyllochron_COMPASS/AML-99_{self.z}_B.csv").values[:,1:]
            #print(compass_clones)
        
        for mutation_tree1 in mutation_trees:
            L = np.zeros((nclones, ncells))
            if self.coeff_mat is not None:
                for cell in range(ncells):
                    #if compass_flag == False:
                        #best_clone = compass_clones[cell]
                        #best_clone = mutation_tree[np.argmax(self.compass_assignment[cell])].copy()
                        #reads = self.df_total_readcounts.loc[cell].values
                        #vreads = self.df_variant_readcounts.loc[cell].values

                        #best_clone[reads <= 5] = -1
                        #mask = (best_clone != -1)  # Create a mask where b is not -1
                    for r in range(nclones):
                        if self.compass_assignment is not None:
                            if compass_flag == False and False:
                                
                                #if np.all((best_clone == 0) == (mutation_tree[r] == 0)) and np.all((best_clone == 1) == (mutation_tree[r] == 1)):
                                if np.array_equal(best_clone[mask], mutation_tree1[r][mask]):
                                    L[r][cell] = 0 #np.log(max(1e-50, self.compass_assignment[cell,r]))
                                else:
                                    L[r][cell] = -1 #1e55 * np.log(max(1e-50, self.compass_assignment[cell,r]))

                            else:
                                L[r][cell] = np.log(max(1e-50, self.compass_assignment[cell,r]))
                        else:
                            L[r][cell] = np.dot(self.coeff_mat[cell], mutation_tree1[r])
            else:
                for cell in range(ncells):
                    for r in range(nclones):
                        zero_elem = np.where(self.df_character_matrix.values[cell] == 0, 1, 0)
                        one_elem = np.where(self.df_character_matrix.values[cell] == 1, 1, 0)
                        L[r][cell] = self.fnweight * np.dot(zero_elem, mutation_tree1[r]) + self.fpweight * np.dot(one_elem, mutation_tree1[r])

            pred_dict = defaultdict(list)
            dir_pred = defaultdict(list)
            for r in range(nclones):
                min_dist = 100
                cand_par = None
                for r2 in range(nclones):
                    if r != r2:
                        if np.all(mutation_tree1[r][mutation_tree1[r2] == 1] == 1):
                            distance = np.linalg.norm(mutation_tree1[r2] - mutation_tree1[r], ord=1)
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


            # Initialize Trivially Longitudinally Observed Assignment

            if prev_solution is not None:
                for i in range(ncells):
                    b[i,0].Start = prev_solution["b"][i,0]
                    for j in range(1,nclones):
                        b[i,j].Start = prev_solution["b"][i,j]
                for t in range(ntimepoints):
                    tau[0,t + 1].Start = prev_solution["tau"][0,t]
                    tau_pred[0,t + 1].Start = prev_solution["tau_pred"][0,t]
                    for j in range(1,nclones):
                        tau[j,t + 1].Start = prev_solution["tau"][j,t]
                        tau_pred[j,t + 1].Start = prev_solution["tau_pred"][j,t]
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

            #########################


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
                        model.addConstr(c_t_sum >= int(self.threshold * self.sample_threshold[t]) * tau[j,t + 1])
                        #model.addConstr(c_t_sum >= 10 * tau[j,t + 1])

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
                
                # tau_pred initialization 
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
                
                for t1 in range(ntimepoints - 1):
                    for t2 in range(t1, ntimepoints - 1):
                        for j in range(nclones):
                            model.addConstr(tau[j, t1 + 1] + (1 - tau_pred[j, t2 + 1]) + tau_pred[j, t2 + 2] <= 2)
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
            
            model.optimize()
            _check_solve_status(model)
            solb = np.rint(np.reshape(list(model.getAttr('x', b).values()), (ncells, nclones)))
            soltau = np.rint(np.reshape(list(model.getAttr('x', tau).values()), (nclones, ntimepoints + 1)))
            soltaupred = np.rint(np.reshape(list(model.getAttr('x', tau_pred).values()), (nclones, ntimepoints + 1)))
            solgamma = np.rint(np.reshape(list(model.getAttr('x', gamma).values()), (nclones, nclones)))
            soltaupres = np.rint(np.reshape(list(model.getAttr('x', tau_pres).values()), (nclones)))
            
            print(soltau)
            print(pred_dict)
            prev_solution = {"b": solb, "tau": soltau, "tau_pred": soltaupred}

            self.likelihood = model.ObjVal
            if self.likelihood > max_likelihood:
                best_solb = solb
                best_mutation_tree = mutation_tree1
                max_likelihood = self.likelihood


        #print(solgamma)
        #print(soltau)

        #print(soltaupred)


        """

        max_likelihood = -np.inf
        best_solb = None
        best_mutation_tree = None
        prev_solution = None
        params = (self.nclones, self.ncells, self.ntimepoints, self)

        with ProcessPoolExecutor() as executor:
            futures = {executor.submit(solveLongitudinallyObservedPerfectPhylogeny.process_mutation_tree, tree, params): tree for tree in mutation_trees}

            for future in futures:
                likelihood, sol, mutation_tree = future.result()
                if likelihood > max_likelihood:
                    max_likelihood = likelihood
                    best_solb = sol["b"]
                    best_mutation_tree = mutation_tree
        
        """
        self.likelihood = max_likelihood
        

        vals_dict = defaultdict(int)
        sol = np.zeros((self.ncells, self.nmutations))
        for i in range(ncells):
            for j in range(nclones):
                if best_solb[i,j] > 0:
                    sol[i] = best_mutation_tree[j]
                    vals_dict[str(j) + "-t" + str(self.timepoints[i])] += 1
        if self.df_character_matrix is not None:
            df_solb = pd.DataFrame(sol, index = self.df_character_matrix.index, columns = self.df_character_matrix.columns, dtype=int)
        else:
            df_solb = pd.DataFrame(sol, index = self.df_total_readcounts.index, columns = self.df_total_readcounts.columns, dtype=int)

        self.solB = df_solb
        self.solT_mut, self.solT_cell = solveLongitudinallyObservedPerfectPhylogeny.generate_perfect_phylogeny(df_solb, self.prefix, self.timepoints)
        

        sol = df_solb.values
        tsol = np.hstack((sol, self.timepoints.reshape(-1, 1)))
        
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
        for cell_id, row in df_binary.iterrows():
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
            clone_prev[mapped_mutations[curr_node]][timepoints[cell_id]] += 1
        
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
