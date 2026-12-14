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

<a name="pre-requisites"></a>
## Pre-requisites
+ python3 (tested with 3.10)
+ [numpy](https://numpy.org/doc/)
+ [pandas](https://pandas.pydata.org/pandas-docs/stable/index.html)
+ [gurobipy](https://www.gurobi.com/documentation/9.0/quickstart_mac/py_python_interface.html) (tested with 10.0.3; requires a Gurobi license)
+ [networkx](https://networkx.org/)
+ [scipy](https://scipy.org/)
+ [ete3](http://etetoolkit.org/)
+ (for the simulator) matplotlib, seaborn
+ (for generating simulation and real data instances) [snakemake (>=5.2.0, <8)](https://snakemake.readthedocs.io) and [COMPASS](https://github.com/cbg-ethz/COMPASS), whose output trees are the `--mutation-tree` input in both Snakefiles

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
* A fractional threshold `--threshold` representing the minimum proportion of cells at a sample assigned to a clone for that clone to be present in that sample. For example, `--threshold 0.10` means that at least 10% of cells in a sample must be assigned to a clone for it to be present in that sample.


<a name="Phyllochron"></a>
### Phyllochron

    usage: phyllochron.py [-i CHARACTER_MATRIX] [-t TIMEPOINTS] [--mutation-tree MUTATION_TREE][-o OUTPUT_PREFIX] [--threshold THRESHOLD] [-z Z] [-a FP] [-b FN] [--ado ADO] [--time-limit TIME_LIMIT]

           phyllochron.py [-r TOTAL_READS] [-v VARIANT_READS] [-t TIMEPOINTS]  [--mutation-tree MUTATION_TREE] [-o OUTPUT_PREFIX] [--threshold THRESHOLD] [-z Z] [-a FP] [-b FN] [--ado ADO] [--time-limit TIME_LIMIT]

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

An example of usage is as follows. These commands simulate a small instance and run Phyllochron on it, using the simulator's true clone tree. Run them from the directory that contains this README file.

    mkdir -p example
    python src/readcount_simulation_engine.py -t 3 --sd 0 -rd 30 --ado 15 --ncells 100 --error-rate 0.01 --nmutations 10 --profiles simulations/adversarial_tree.csv -o example/
    python src/phyllochron.py -r example/phyllochron_100_3_0.01_0_total_readcounts.csv -v example/phyllochron_100_3_0.01_0_variant_readcounts.csv -t example/phyllochron_100_3_0.01_0_timepoints.csv --mutation-tree example/gt_tree_100_3_0.01_0.csv --threshold 0.05 -a 0.001 -b 0.009 -o example/phyllochron

<a name="data"></a>
### Data
The read count and timepoint inputs for AML-38, AML-63, AML-88, AML-97 and AML-99 are stored in `data/AML/method_input`. The COMPASS trees that the `data/AML/Snakefile` rules use as `--mutation-tree` are not included.
