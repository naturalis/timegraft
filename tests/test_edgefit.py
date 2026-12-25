"""Branch lengths fitted to distances (#148), and the solver that replaced lstsq's SVD driver (#210)."""

import dendropy
import numpy as np
import pytest

from timegraft import edgefit


def _tree(newick):
    return dendropy.Tree.get(data=newick, schema="newick", rooting="force-unrooted")


def _patristic(tree, labels):
    pdm = tree.phylogenetic_distance_matrix()
    taxa = {t.label: t for t in tree.taxon_namespace}
    return np.array([[pdm(taxa[a], taxa[b]) if a != b else 0.0 for b in labels] for a in labels])


def test_lengths_of_an_additive_tree_are_recovered():
    true = _tree("((A:0.1,B:0.2):0.05,C:0.3,(D:0.15,E:0.25):0.1);")
    labels = list("ABCDE")
    dist = _patristic(true, labels)
    fitted = edgefit.fit_lengths(_tree("((A,B),C,(D,E));"), labels, dist)
    assert np.allclose(_patristic(fitted, labels), dist, atol=1e-9)


def test_the_fit_does_not_use_lstsqs_svd_driver(monkeypatch):
    """A genus of the #210 slice stopped with "SVD did not converge in Linear Least Squares" in a bootstrap tree."""
    def fails(*args, **kwargs):
        raise np.linalg.LinAlgError("SVD did not converge in Linear Least Squares")

    monkeypatch.setattr(np.linalg, "lstsq", fails)
    labels = list("ABCDE")
    dist = _patristic(_tree("((A:0.1,B:0.2):0.05,C:0.3,(D:0.15,E:0.25):0.1);"), labels)
    dist[0, 1] = dist[1, 0] = 0.9  # not additive: some fitted lengths come out negative, so NNLS runs too
    fitted = edgefit.fit_lengths(_tree("((A,B),C,(D,E));"), labels, dist)
    assert all(e.length >= 0 for e in fitted.preorder_edge_iter() if e.tail_node is not None)


def test_the_symmetric_solver_gives_lstsqs_minimum_norm_solution():
    rng = np.random.default_rng(3)
    A = (rng.random((40, 12)) < 0.4).astype(float)
    A[:, 11] = A[:, 10]  # a singular system, as identical columns of a tree give
    b = rng.random(40)
    expected = np.linalg.lstsq(A, b, rcond=None)[0]
    assert np.allclose(edgefit._lstsq_sym(A.T @ A, A.T @ b), expected, atol=1e-8)


def test_nnls_matches_a_brute_force_search():
    rng = np.random.default_rng(5)
    A, b = rng.random((10, 3)), rng.random(10) - 0.6
    x = edgefit.nnls(A, b)
    best = min((np.linalg.norm(A[:, list(s)] @ np.linalg.lstsq(A[:, list(s)], b, rcond=None)[0] - b), s)
               for s in [(), (0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]
               if not s or (np.linalg.lstsq(A[:, list(s)], b, rcond=None)[0] >= 0).all())
    assert (x >= 0).all() and np.linalg.norm(A @ x - b) == pytest.approx(best[0], abs=1e-9)


def test_distances_that_are_not_finite_are_refused():
    dist = np.zeros((3, 3))
    dist[0, 1] = dist[1, 0] = np.nan
    with pytest.raises(ValueError, match="not all finite"):
        edgefit.fit_lengths(_tree("(A,B,C);"), list("ABC"), dist)
