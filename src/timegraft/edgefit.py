"""Branch lengths for a fixed tree from a distance matrix, by non-negative least squares (#148).

An ML genus tree (#149) gives the topology and its bootstrap trees; its branch lengths are substitutions per site
under the model IQ-TREE chose, about twice the K2P distances on COI (``docs/science/results/
2026-12-ml-genus-trees.md``). The crown age settings were set on K2P distances, so with ``ml.lengths: k2p`` the
lengths of the ML topology are fitted again to the K2P distances: the lengths ``l`` that minimise
``sum over pairs (d_ij - path_ij(l))^2`` with every ``l >= 0`` (ordinary least squares on the tree, as in
Fitch-Margoliash without weights), solved with the active-set method of Lawson and Hanson on the normal equations.
"""

from __future__ import annotations

import dendropy
import numpy as np


def nnls(A: np.ndarray, b: np.ndarray, max_iter: int | None = None, tol: float = 1e-10) -> np.ndarray:
    """Solve min ||Ax - b|| subject to x >= 0: the active-set method of Lawson and Hanson (1974), on the normal
    equations as in the fast variant of Bro and de Jong (1997), so each step solves a system of the size of
    ``x`` rather than of ``b``."""
    return _fnnls(A.T @ A, A.T @ b, max_iter, tol)


def _lstsq_sym(M: np.ndarray, rhs: np.ndarray) -> np.ndarray:
    """The minimum-norm least-squares solution of ``M x = rhs`` for a symmetric positive semi-definite ``M``
    (here ``A.T @ A``), from its eigendecomposition: the same solution ``np.linalg.lstsq`` gives, without the SVD
    driver (LAPACK gelsd) that can fail to converge on a singular, finite matrix ("SVD did not converge in Linear
    Least Squares": a genus of the #210 slice). Eigenvalues below ``n * eps`` of the largest are taken as zero,
    as ``lstsq`` treats small singular values."""
    if M.size == 0:
        return np.zeros(0)
    w, V = np.linalg.eigh(M)
    keep = w > max(w.max(), 0.0) * M.shape[0] * np.finfo(float).eps
    return V[:, keep] @ ((V[:, keep].T @ rhs) / w[keep])


def _fnnls(AtA: np.ndarray, Atb: np.ndarray, max_iter: int | None = None, tol: float = 1e-10) -> np.ndarray:
    n = len(Atb)
    x = np.zeros(n)
    passive = np.zeros(n, dtype=bool)
    w = Atb - AtA @ x
    max_iter = max_iter or 3 * n
    for _ in range(max_iter):
        if passive.all() or w[~passive].max(initial=-np.inf) <= tol:
            break
        passive[int(np.argmax(np.where(passive, -np.inf, w)))] = True
        while True:
            z = np.zeros(n)
            idx = np.flatnonzero(passive)
            z[idx] = _lstsq_sym(AtA[np.ix_(idx, idx)], Atb[idx])
            if z[idx].min() > tol:
                break
            neg = passive & (z <= tol)
            alpha = np.min(x[neg] / np.maximum(x[neg] - z[neg], 1e-300))
            x = x + alpha * (z - x)
            passive &= x > tol
        x = z
        w = Atb - AtA @ x
    return np.maximum(x, 0.0)


def fit_lengths(tree: dendropy.Tree, labels: list[str], dist: np.ndarray) -> dendropy.Tree:
    """Set the branch lengths of ``tree`` (its topology unchanged) to fit ``dist`` (rows and columns as
    ``labels``) by non-negative least squares. Returns the tree, changed in place."""
    index = {name: i for i, name in enumerate(labels)}
    n = len(labels)
    edges = [nd.edge for nd in tree.postorder_node_iter() if nd is not tree.seed_node]
    below = {}
    for nd in tree.postorder_node_iter():
        mask = np.zeros(n, dtype=bool)
        if nd.is_leaf():
            mask[index[nd.taxon.label]] = True
        else:
            for child in nd.child_node_iter():
                mask |= below[child]
        below[nd] = mask
    iu, ju = np.triu_indices(n, 1)
    A = np.empty((len(iu), len(edges)))
    for k, edge in enumerate(edges):
        side = below[edge.head_node]
        A[:, k] = side[iu] != side[ju]
    b = dist[iu, ju]
    if not np.isfinite(b).all():
        raise ValueError("fit_lengths: the distances are not all finite")
    AtA, Atb = A.T @ A, A.T @ b
    lengths = _lstsq_sym(AtA, Atb)  # the least-squares lengths of A x = b, as lstsq on A would give
    if lengths.min() < -1e-12:  # only then the constrained problem differs from the unconstrained one
        lengths = _fnnls(AtA, Atb)
    for edge, length in zip(edges, lengths):
        edge.length = float(length)
    return tree
