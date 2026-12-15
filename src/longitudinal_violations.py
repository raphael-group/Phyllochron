"""Count longitudinal violations in a cell-by-mutation genotype matrix.

This is the metric behind the longitudinal-violation panels (Fig. 2B/E) in
notebooks/simulation_visualizations.ipynb. A clone is a distinct genotype
(row pattern); it is present in a sample if at least `threshold` of that
sample's cells have it. Each present clone is compared with its nearest
present ancestor: the present clone whose mutations are the largest strict
subset of its own. A violation is counted when

* a clone's presence is not contiguous (it disappears and comes back);
* a clone first appears before its nearest present ancestor does;
* a clone first appears too late: after the ancestor's last sample plus one
  ('definitions', the rule the simulator uses by default) or after the
  ancestor's last sample ('theorem', Theorem 4.2).

In a perfect phylogeny the strict subsets of a clone are nested, so the
nearest present ancestor is unique. For other matrices ties are broken by
the genotype's string, so the count is deterministic.
"""
from collections import defaultdict

import numpy as np


def clone_presence(matrix, size, threshold=1):
    """Map each clone (tuple of 0/1) to the sorted samples where it is present."""
    matrix = (np.asarray(matrix) != 0).astype(int)
    samples = np.repeat(np.arange(len(size)), size)
    if len(samples) != matrix.shape[0]:
        raise ValueError(f"size sums to {len(samples)} cells but the matrix has {matrix.shape[0]} rows")
    counts = defaultdict(lambda: defaultdict(int))
    for row, sample in zip(matrix, samples):
        counts[tuple(row)][int(sample)] += 1
    presence = {}
    for clone, per_sample in counts.items():
        present = sorted(t for t, c in per_sample.items() if c >= threshold)
        if present:
            presence[clone] = present
    return presence


def nearest_present_ancestor(clone, presence):
    """The present clone whose mutations are the largest strict subset of clone's, or None."""
    best = None
    for other in presence:
        if other == clone or any(o and not c for o, c in zip(other, clone)):
            continue
        key = (sum(other), "".join(map(str, other)))
        if best is None or key > best[0]:
            best = (key, other)
    return None if best is None else best[1]


def count_longitudinal_violations(matrix, size, threshold=1, rule="definitions", verbose=False):
    """Number of longitudinal violations; see the module docstring.

    matrix: cells x mutations, rows ordered by sample; size: cells per sample.
    """
    if rule not in ("definitions", "theorem"):
        raise ValueError(f"rule must be 'definitions' or 'theorem', got {rule!r}")
    late_offset = 1 if rule == "definitions" else 0
    presence = clone_presence(matrix, size, threshold)
    violations = 0
    for clone, samples in presence.items():
        if samples != list(range(samples[0], samples[-1] + 1)):
            violations += 1
            if verbose:
                print("not contiguous", clone, samples)
        parent = nearest_present_ancestor(clone, presence)
        if parent is None:
            continue
        first, parent_first, parent_last = samples[0], presence[parent][0], presence[parent][-1]
        if first < parent_first:
            violations += 1
            if verbose:
                print("before its ancestor", clone, samples, "|", parent, presence[parent])
        if first > parent_last + late_offset:
            violations += 1
            if verbose:
                print("after its ancestor ended", clone, samples, "|", parent, presence[parent])
    return violations
