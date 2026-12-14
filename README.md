# Phyllochron (Maximum Likelihood Assignment for Longitudinal Reconstruction)

<!-- ![Overview of Phyllochron](phyllochron.png) -->
![screenshot](phyllochron.png)
Phyllochron employs an MILP to solve the Maximum Likelihood Longitudinal Assignment Problem to infer a Longitudinally Observed Perfect Phylogeny Time-Labelled Matrix.

Phyllochron takes as input: 
* Variant and total read counts associated with each cell
* Discrete timepoints associated with each cell
* A perfect phylogeny clone tree
* A fractional threshold representing the minimum proportion of cells at a sample assigned to a clone for that clone to be present in that sample

## Contents

  1. [Pre-requisites](#pre-requisites)
  2. [Usage instructions](#usage)
     * [I/O formats](#io)
     * [Phyllochron](#Phyllochron)
     * [Example](#example)
     * [Tree search and the longitudinal rule](#search)
     * [Likelihood-ratio test](#lrt)
  3. [Clone trees from COMPASS](#compass)
  4. [Data](#data)
  5. [Tests](#tests)

<a name="pre-requisites"></a>
## Pre-requisites
`environment.yml` pins the versions the code was tested with:

    conda env create -f environment.yml
    conda activate phyllochron

It contains:
+ python3 (tested with 3.10)
+ [numpy](https://numpy.org/doc/), [pandas](https://pandas.pydata.org/pandas-docs/stable/index.html), [scipy](https://scipy.org/), [networkx](https://networkx.org/)
+ [gurobipy](https://www.gurobi.com/documentation/9.0/quickstart_mac/py_python_interface.html) (published results used 10.0.3; 11 and later also work). Gurobi needs a license: gurobipy's bundled license only solves models with at most 2000 variables and constraints, which covers the smoke test but not real data. Academic licenses are free.
+ (for `src/generate_phalcon_input.py`, `src/generate_scistree_input.py` and the notebooks) matplotlib, seaborn; `notebooks/simulation_visualizations.ipynb` also needs [ete3](http://etetoolkit.org/) (not in `environment.yml`; `pip install ete3`)
+ (for generating simulation and real data instances) [snakemake (>=5.2.0, <8)](https://snakemake.readthedocs.io) and [COMPASS](https://github.com/cbg-ethz/COMPASS), whose output trees are the `--mutation-tree` input in both Snakefiles (see [Clone trees from COMPASS](#compass))
+ (only for preprocessing the AML `.loom` files; untested and not in `environment.yml`) loompy, numba, pyahocorasick

<a name="usage"></a>
## Usage instructions

<a name="io"></a>
### I/O formats
The input for Phyllochron is 
* A comma-delimited file, which has on each line the variant read counts associated with a single cell for each mutation locus.
    * Example: `data/AML/method_input/AML-63_variant_readcounts.csv`
* A comma-delimited file, which has on each line the total read counts associated with a single cell for each mutation locus.
    * Example: `data/AML/method_input/AML-63_total_readcounts.csv`
Alternatively, instead of readcount information, Phyllochron can also take in a character matrix as input (`-i`).
* A comma-delimited file, which has on each line the character state associated with a single cell for each mutation locus.

* A comma-delimited file, which has on each line the timepoint associated with each cell.
    * Example: `data/AML/method_input/AML-63_timepoints.csv`
* A tab-delimited file, which has on each line a binary clone profile corresponding to the mutation profile assigned to all present clones.
    * The Snakefiles take this tree from COMPASS output (`COMPASS/*_nodes_genotypes.tsv`), which is not included in the repository. The simulator writes the true tree as `gt_tree_*.csv` (see the example below).
* A fractional threshold `--threshold` representing the minimum proportion of cells at a sample assigned to a clone for that clone to be present in that sample. For example, `--threshold 0.10` means that at least 10% of cells in a sample must be assigned to a clone for it to be present in that sample. The count is rounded up to whole cells (0.05 of 30 cells is 2 cells), and `--threshold 1` is a special case meaning at least one cell.


<a name="Phyllochron"></a>
### Phyllochron

    usage: phyllochron.py [-i CHARACTER_MATRIX] [-t TIMEPOINTS] [--mutation-tree MUTATION_TREE][-o OUTPUT_PREFIX] [--threshold THRESHOLD] [-z Z] [-a FP] [-b FN] [--ado ADO] [--time-limit TIME_LIMIT] [options below]

           phyllochron.py [-r TOTAL_READS] [-v VARIANT_READS] [-t TIMEPOINTS]  [--mutation-tree MUTATION_TREE] [-o OUTPUT_PREFIX] [--threshold THRESHOLD] [-z Z] [-a FP] [-b FN] [--ado ADO] [--time-limit TIME_LIMIT] [options below]

    required arguments:
      -i CHARACTER_MATRIX   filepath for the character matrix csv file     
      or
      -r TOTAL_READS   filepath for the total read counts csv file     
      -v VARIANT_READS   filepath for the variant read counts csv file     
      and
      --mutation-tree MUTATION_TREE filepath for the mutation tree csv file
      -t TIMEPOINTS   filepath for the timepoints file  
      -o OUTPUT_PREFIX filepath indicating the output prefix for all output files
    optional arguments:
      --threshold THRESHOLD  fractional clonal presence threshold. Default is 0.05
      -z Z  exact number of clones that must be present in the solution (integer). Default: no constraint
      -a FP false positive error rate. Default is a = 0.001
      -b FN false negative error rate (used in character-matrix mode only). Default is b = 0.001
      --ado ADO precision parameter for ADO. Default is ado = 15
      --time-limit TIME_LIMIT time limit for solver in seconds. Default is 1800 seconds
      --run-pp True|False  drop the longitudinal constraints (perfect phylogeny only). Default is False
      --run-compass-likelihood True|False  score cells with COMPASS's SNV likelihood instead of the beta-binomial model. Default is False
      --compass-seqerror RATE  sequencing error rate in the COMPASS likelihood; give the value COMPASS ran with (--seqerror). Default is 0.02, COMPASS's default
      --compass-assignment FILE  maximize COMPASS's cell assignment probabilities (COMPASS/*_cellAssignmentProbs.tsv) instead of a read-count likelihood
      --longitudinal-rule theorem|definitions  see below. Default is theorem
      --mip-gap GAP  relative MIP gap at which Gurobi stops. Default is Gurobi's (1e-4); use 0 to prove optimality
      --brute-force-search True|False  also score every rooted tree on the mutations. Default is False
      --spr-search True|False  hill-climb over trees by SPR moves. Default is False
      --spr-max-iter N  maximum number of SPR moves. Default is 10

Phyllochron writes `<prefix>_B.csv` (the genotype assigned to each cell), `<prefix>_tree.newick`, `<prefix>_tree.dot`, `<prefix>_tree_without_cells.dot`, `<prefix>_tree.graphml`, `<prefix>_tree_edges.csv` and `<prefix>_clone_prev.csv` (cells per clone and sample). With a tree search it also writes `<prefix>_selected_mutation_tree.csv`, the tree it chose.

<a name="example"></a>
### Example
`simulations/ground_truth_rc` holds a simulated instance: 3 samples of 100 cells and 10 mutations, with its true clone tree (`gt_tree_*.csv`) and true genotypes (`gt_readcount_*.csv`). From the repository root:

    mkdir -p example
    G=simulations/ground_truth_rc/phyllochron_100_3_0.01_0
    python src/phyllochron.py -r ${G}_total_readcounts.csv -v ${G}_variant_readcounts.csv -t ${G}_timepoints.csv \
        --mutation-tree simulations/ground_truth_rc/gt_tree_100_3_0.01_0.csv -o example/phyllochron

This takes a few seconds with a full Gurobi license (the bundled license is too small for it). It reaches the proven optimum, log-likelihood 4501.7280; 99.3% of genotype entries match the truth. The instance was made with the simulator's settings in `simulations/config.yaml` (the Snakefile's `simulate` rule for n=100, t=3, error rate 0.01, seed 0). Run from `simulations/`:

    python ../src/readcount_simulation_engine.py -t 3 --sd 0 -rd 30 --ado 15 --ncells 100 -o ground_truth_rc/ \
        --error-rate 0.01 --profiles adversarial_tree.csv --nmutations 10

This also writes inputs for the competing methods (SCITE, SPhyR, COMPASS, PhyloVar, scLongTree), which aren't committed. `--profiles` is accepted but not used: the simulator draws its own random tree.

<a name="search"></a>
### Tree search and the longitudinal rule
By default Phyllochron keeps the input clone tree fixed and only assigns cells to its clones. Two opt-in searches change the tree; each solves one MILP per candidate tree:
* `--spr-search True` starts from the input tree and repeatedly moves to the best tree one subtree-prune-and-regraft move away (cut a clone with its descendants and attach it below another clone). It stops when no move improves the likelihood or after `--spr-max-iter` moves. Clones keep the mutations they gain, so the number of clones doesn't change.
* `--brute-force-search True` scores every rooted tree with one clone per mutation (n<sup>n-1</sup> trees for n mutations) as well as the input tree. This is practical only for about 6 mutations or fewer.

Neither search can be combined with `--compass-assignment`, whose probabilities belong to the input tree's clones.

`--longitudinal-rule` sets when a clone may first appear relative to its nearest present ancestor. With `theorem` (Theorem 4.2, the default), the clone must first appear no later than the ancestor's last sample. With `definitions` (the preprint's definitions and printed MILP), it may also first appear in the sample right after it. The simulator has the same option, but its default is `definitions`, which the published simulations used.

<a name="lrt"></a>
### Likelihood-ratio test
`src/phyllochron_lrt.py` tests whether the longitudinal constraints fit the data worse than the perfect phylogeny alone. It fits both models with the same tree and settings and MIP gap 0, and reports λ = 2(logL<sub>PP</sub> − logL<sub>longitudinal</sub>). The p-value comes from a parametric bootstrap: each null replicate draws variant reads from the longitudinal fit, refits both models, and recomputes λ. Replicates are seeded, and the work can be split across jobs:

    python src/phyllochron_lrt.py -r TOTAL -v VARIANT -t TIMEPOINTS --mutation-tree TREE [phyllochron options] --replicates 100 --seed 0 -o out/patient
    # or in parts:
    python src/phyllochron_lrt.py ... --first-replicate 0  --replicates 50 --no-summary -o out/patient
    python src/phyllochron_lrt.py ... --first-replicate 50 --replicates 50 --no-summary -o out/patient
    python src/phyllochron_lrt.py --combine -o out/patient

The result is in `out/patient_lrt_summary.csv`. For AML-99 with the preprint's settings, `cd data/AML && snakemake -j1 LRT/AML-99_lrt_summary.csv` runs it.

<a name="compass"></a>
## Clone trees from COMPASS
Both Snakefiles take the `--mutation-tree` input from [COMPASS](https://github.com/cbg-ethz/COMPASS) output (`COMPASS/*_nodes_genotypes.tsv`). These trees are not in the repository, so COMPASS must run before Phyllochron. Set `COMPASS_installation` in the Snakefile's `config.yaml`; the `compass*` rules then run it. The commands are:

* Simulations (`simulations/Snakefile`, rule `compass`): `COMPASS -i ground_truth_rc/compass_<n>_<t>_<rate>_<seed> -o COMPASS/compass_<n>_<t>_<rate>_<seed> --nchains 1 --chainlength 500 --CNA 0 --seqerror 0.001`
* AML (`data/AML/Snakefile`, rules `compass_AML_*`): `COMPASS -i method_input/<patient>_COMPASS -o COMPASS/<patient> --nchains N --chainlength L --seqerror 0.001 --CNA 0 -d 0 [--nodecost C]`. AML-88, AML-97 and AML-99 use 100 chains of length 2000; AML-38 and AML-63 use 10 chains of length 200. AML-97 uses `--nodecost 5` and AML-99 uses `--nodecost 1`.

The COMPASS version behind the preprint isn't recorded. COMPASS's main branch is compiled with OpenMP, which Apple clang rejects, so on macOS build the `no_OMP` branch (commit 6fe4c57 builds). COMPASS's trees can't be reproduced exactly: the OpenMP build seeds each chain with `srand(i)` inside a parallel loop, but `rand()` shares one state across threads. Keep the trees you use with the results.

<a name="data"></a>
## Data
The read count and timepoint inputs for AML-38, AML-63, AML-88, AML-97 and AML-99 are stored in `data/AML/method_input`, with the number of cells per sample in `*_data_size.json`. The COMPASS trees that the `data/AML/Snakefile` rules use as `--mutation-tree` are not included.

The preprint reports AML-99 only; `data/AML/Snakefile` marks which rule produced it and which rules are not in the preprint.

The inputs come from the single-cell DNA sequencing of Morita et al. (2020), [Clonal evolution of acute myeloid leukemia revealed by high-throughput single-cell genomics](https://doi.org/10.1038/s41467-020-19119-8), *Nature Communications* 11:5327. Its data availability statement lists the single-cell and bulk sequencing data under NCBI BioProject [PRJNA648656](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA648656). The preprocessing rules read Tapestri `.loom` files named `raw_data/<patient>-00<sample>.loom` (for example `raw_data/AML-99-001.loom`), the Tapestri pipeline's output; this repository doesn't record where the `.loom` files used for the preprint were obtained.

<a name="tests"></a>
## Tests
`pytest -q tests` checks that the simulator regenerates the example and that Phyllochron, both longitudinal rules, the tree-search helpers and the likelihood-ratio test work on small inputs. It also checks the longitudinal-violation metric that the simulation figures use (`src/longitudinal_violations.py`). It runs under gurobipy's bundled license. GitHub Actions runs it on every push (`.github/workflows/smoke-test.yml`).
