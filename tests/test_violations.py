"""src/longitudinal_violations.py: the longitudinal-violation metric (Fig. 2B/E)."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'src'))
from longitudinal_violations import count_longitudinal_violations, nearest_present_ancestor  # noqa: E402


def matrix_from(samples):
    """samples: one list per sample of (genotype, number of cells)."""
    rows, size = [], []
    for sample in samples:
        size.append(sum(n for _, n in sample))
        for genotype, n in sample:
            rows.extend([genotype] * n)
    return np.array(rows), size


ROOT, A, AB, AC = (0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 0, 1)


def test_valid_history_has_no_violations():
    m, size = matrix_from([[(ROOT, 5), (A, 3)], [(A, 4), (AB, 2)], [(AB, 5), (AC, 1)]])
    assert count_longitudinal_violations(m, size) == 0


def test_child_appearing_two_samples_after_parent_ended():
    # A is present only in sample 0; its child AB first appears in sample 2.
    # The sibling AC is listed first, which hid the violation from the old
    # notebook metric (it checked only A's first descendant, AC): 0 instead of 1.
    m, size = matrix_from([[(ROOT, 5), (AC, 1), (A, 3)], [(ROOT, 5), (AC, 1)], [(ROOT, 3), (AC, 1), (AB, 2)]])
    assert count_longitudinal_violations(m, size) == 1


def test_each_child_before_its_parent_counts():
    # AB and AC are both present before their parent A.
    m, size = matrix_from([[(ROOT, 5), (AB, 1), (AC, 1)], [(A, 3), (AB, 1), (AC, 1)]])
    assert count_longitudinal_violations(m, size) == 2


def test_nearest_ancestor_is_used_not_the_root():
    # AB appears with the root but before its parent A.
    m, size = matrix_from([[(ROOT, 5), (AB, 2)], [(ROOT, 5), (A, 2), (AB, 2)]])
    assert count_longitudinal_violations(m, size) == 1


def test_gap_in_presence_counts():
    m, size = matrix_from([[(ROOT, 5), (A, 2)], [(ROOT, 5)], [(ROOT, 5), (A, 2)]])
    assert count_longitudinal_violations(m, size) == 1


def test_rules_differ_on_child_after_parents_last_sample():
    # A is present in sample 0 only; AB first appears in sample 1.
    m, size = matrix_from([[(ROOT, 5), (A, 3)], [(ROOT, 5), (AB, 2)]])
    assert count_longitudinal_violations(m, size, rule='definitions') == 0
    assert count_longitudinal_violations(m, size, rule='theorem') == 1


def test_threshold_ignores_rare_clones():
    m, size = matrix_from([[(ROOT, 5), (AB, 1)], [(ROOT, 5), (A, 3), (AB, 3)]])
    assert count_longitudinal_violations(m, size, threshold=1) == 1
    assert count_longitudinal_violations(m, size, threshold=2) == 0


def test_nearest_present_ancestor():
    presence = {ROOT: [0], A: [0], AB: [1]}
    assert nearest_present_ancestor(AB, presence) == A
    assert nearest_present_ancestor(A, presence) == ROOT
    assert nearest_present_ancestor(ROOT, presence) is None


def test_size_must_match_rows():
    with pytest.raises(ValueError):
        count_longitudinal_violations(np.zeros((4, 2)), [2, 3])
