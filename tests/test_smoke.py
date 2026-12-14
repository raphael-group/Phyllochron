"""Smoke tests for Phyllochron. Every model fits gurobipy's bundled size-limited license.

Run from the repository root: pytest -q tests
"""
import contextlib
import filecmp
import io
import itertools
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from scipy.stats import betabinom

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, 'src')
EXAMPLE = os.path.join(ROOT, 'simulations', 'ground_truth_rc')
PRE = 'phyllochron_100_3_0.01_0'
sys.path.insert(0, SRC)

import solveLongitudinallyObservedPerfectPhylogeny as solver_module  # noqa: E402
Solver = solver_module.solveLongitudinallyObservedPerfectPhylogeny

ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', MPLBACKEND='Agg')


def run(cmd, cwd):
    result = subprocess.run([sys.executable, *cmd], cwd=cwd, env=ENV, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout[-2000:] + result.stderr[-2000:]
    return result


@pytest.fixture(scope='module')
def example_subset(tmp_path_factory):
    """First 10 cells of each sample of the shipped example (the full example is too large for the bundled license)."""
    out = tmp_path_factory.mktemp('subset')
    R = pd.read_csv(f'{EXAMPLE}/{PRE}_total_readcounts.csv', index_col=0)
    V = pd.read_csv(f'{EXAMPLE}/{PRE}_variant_readcounts.csv', index_col=0)
    T = pd.read_csv(f'{EXAMPLE}/{PRE}_timepoints.csv', index_col=0)
    truth = pd.read_csv(f'{EXAMPLE}/gt_readcount_100_3_0.01_0.csv', index_col=0)
    keep = np.concatenate([np.flatnonzero(T['timepoints'].values == t)[:10] for t in range(3)])
    files = {'r': out / 'total.csv', 'v': out / 'variant.csv', 't': out / 'timepoints.csv'}
    R.iloc[keep].to_csv(files['r'])
    V.iloc[keep].to_csv(files['v'])
    T.iloc[keep].to_csv(files['t'])
    files['tree'] = f'{EXAMPLE}/gt_tree_100_3_0.01_0.csv'
    files['truth'] = truth.iloc[keep]
    files['dir'] = out
    return files


def test_simulator_regenerates_example(tmp_path):
    (tmp_path / 'ground_truth_rc').mkdir()
    run([f'{SRC}/readcount_simulation_engine.py', '-t', '3', '--sd', '0', '-rd', '30', '--ado', '15', '--ncells', '100',
         '-o', 'ground_truth_rc/', '--error-rate', '0.01', '--profiles', 'adversarial_tree.csv', '--nmutations', '10'],
        cwd=tmp_path)
    for name in (f'{PRE}_total_readcounts.csv', f'{PRE}_variant_readcounts.csv', f'{PRE}_timepoints.csv',
                 'gt_tree_100_3_0.01_0.csv', 'gt_readcount_100_3_0.01_0.csv'):
        assert filecmp.cmp(tmp_path / 'ground_truth_rc' / name, f'{EXAMPLE}/{name}', shallow=False), name


def test_phyllochron_on_example_subset(example_subset):
    prefix = example_subset['dir'] / 'phyllochron'
    log = run([f'{SRC}/phyllochron.py', '-r', str(example_subset['r']), '-v', str(example_subset['v']),
               '-t', str(example_subset['t']), '--mutation-tree', example_subset['tree'], '-o', str(prefix)], cwd=ROOT)
    assert 'Optimal solution found' in log.stdout
    objective = [line for line in log.stdout.splitlines() if line.startswith('Best objective')][-1]
    assert float(objective.split()[2].rstrip(',')) == pytest.approx(451.7065, abs=1e-3)
    B = pd.read_csv(f'{prefix}_B.csv', index_col=0)
    assert (B.values == example_subset['truth'].values).mean() >= 0.98
    for suffix in ('_tree.newick', '_tree.dot', '_tree_edges.csv', '_clone_prev.csv'):
        assert os.path.exists(f'{prefix}{suffix}')


def test_lrt_on_example_subset(example_subset):
    prefix = example_subset['dir'] / 'lrt'
    run([f'{SRC}/phyllochron_lrt.py', '-r', str(example_subset['r']), '-v', str(example_subset['v']),
         '-t', str(example_subset['t']), '--mutation-tree', example_subset['tree'], '--replicates', '2', '-o', str(prefix)],
        cwd=ROOT)
    summary = pd.read_csv(f'{prefix}_lrt_summary.csv').iloc[0]
    assert summary['replicates'] == 2 and summary['lambda'] >= -1e-6 and 0 < summary['p_value'] <= 1
    assert summary['all_solves_optimal']


# Both longitudinal rules against exhaustive enumeration of cell assignments.

def _random_instance(seed, ncell_per_t=2, T=3, m=3):
    rng = np.random.default_rng(seed)
    parent = {0: None, **{v: int(rng.integers(0, v)) for v in range(1, m)}}
    prof = [np.zeros(m, int)]
    for v in range(m):
        p, u = np.zeros(m, int), v
        while u is not None:
            p[u] = 1
            u = parent[u]
        prof.append(p)
    prof = np.array(prof)
    n = ncell_per_t * T
    tp = np.repeat(np.arange(T), ncell_per_t)
    true = rng.integers(0, len(prof), n)
    R = rng.poisson(8, (n, m))
    R[R == 0] = 1
    f = np.where(prof[true] == 1, 0.5, 0.001)
    Q = betabinom.rvs(R, f * 15, (1 - f) * 15, random_state=rng)
    return prof, tp, R, Q


def _valid(assign, tp, prof, T, rule):
    C = len(prof)
    pres = np.zeros((C, T), bool)
    for i, c in enumerate(assign):
        pres[c, tp[i]] = True
    for c in range(C):
        ts = np.flatnonzero(pres[c])
        if len(ts) and ts[-1] - ts[0] + 1 != len(ts):
            return False  # a clone can't reappear after going extinct
    present = pres.any(1)
    for c in np.flatnonzero(present):
        anc = [a for a in np.flatnonzero(present) if a != c and np.all(prof[c][prof[a] == 1] == 1)]
        if not anc:
            continue
        phi = min(anc, key=lambda a: np.abs(prof[a] - prof[c]).sum())
        tc, ta = np.flatnonzero(pres[c]), np.flatnonzero(pres[phi])
        if tc[0] < ta[0] or tc[0] > ta[-1] + (1 if rule == 'definitions' else 0):
            return False
    return True


@pytest.mark.parametrize('seed', [1, 3, 27])
@pytest.mark.parametrize('rule', ['theorem', 'definitions'])
def test_longitudinal_rule_matches_enumeration(tmp_path, seed, rule):
    T = 3 if seed % 2 == 0 else 4
    prof, tp, R, Q = _random_instance(seed, T=T)
    cols = [f'm{j}' for j in range(prof.shape[1])]
    with contextlib.redirect_stdout(io.StringIO()):
        s = Solver(prof.astype(float), timepoints=tp, df_total_readcounts=pd.DataFrame(R, columns=cols),
                   df_variant_readcounts=pd.DataFrame(Q, columns=cols), fp=0.001, fn=0.001, threshold=1,
                   prefix=str(tmp_path / 's'), longitudinal_rule=rule)
        s.solveML_LA()
    L = np.array([[np.dot(s.coeff_mat[i], prof[c]) for i in range(len(tp))] for c in range(len(prof))])
    best = max(sum(L[c, i] for i, c in enumerate(a)) for a in itertools.product(range(len(prof)), repeat=len(tp))
               if _valid(a, tp, prof, T, rule))
    assert s.likelihood == pytest.approx(best, abs=1e-6)


def _is_perfect_phylogeny(tree):
    cols = [frozenset(np.flatnonzero(c == 1)) for c in np.asarray(tree).T]
    return all(a <= b or b <= a or not (a & b) for a in cols for b in cols)


def test_enumerate_topologies():
    for m in range(1, 6):
        with contextlib.redirect_stderr(io.StringIO()):
            trees = solver_module._enumerate_topologies(m)
        assert len(trees) == m ** (m - 1) == len({t.astype(int).tobytes() for t in trees})
        assert all(_is_perfect_phylogeny(t) and t[0].sum() == 0 for t in trees)


def test_spr_neighbours():
    chain = np.array([[0, 0, 0, 0], [1, 0, 0, 0], [1, 1, 0, 0], [1, 1, 1, 0], [1, 1, 1, 1]], float)
    neighbours = solver_module._spr_neighbours(chain)
    assert len(neighbours) == 6
    assert all(_is_perfect_phylogeny(t) and not np.array_equal(t, chain) for t in neighbours)
    # every clone keeps the mutations it gains relative to its parent
    assert all(_gained(t) == _gained(chain) for t in neighbours)


def _gained(tree):
    rows = [frozenset(np.flatnonzero(r == 1)) for r in tree]
    gained = []
    for i, r in enumerate(rows):
        parents = [rows[j] for j in range(len(rows)) if rows[j] < r]
        gained.append(r - max(parents, key=len, default=frozenset()))
    return gained


def test_presence_threshold_rounds_up():
    from types import SimpleNamespace
    solver = SimpleNamespace(threshold=0.05, sample_threshold=[100, 30, 10, 4414])
    min_cells = solver_module.solveLongitudinallyObservedPerfectPhylogeny._min_cells
    assert [min_cells(solver, t) for t in range(4)] == [5, 2, 1, 221]
    solver.threshold = 0.001
    assert min_cells(solver, 3) == 5


def test_example_missing_entries_cover_all_columns():
    R = pd.read_csv(f'{EXAMPLE}/{PRE}_total_readcounts.csv', index_col=0)
    missing = R.values == 0
    assert missing.sum() == 30            # floor(0.01 * 300 cells * 10 mutations), no repeats
    assert (missing.sum(axis=0) > 0).sum() >= 8
