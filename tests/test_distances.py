"""The vectorised k-mer distance matrix (#112): the same numbers as the pairwise ``distances.kmer``."""

import numpy as np
import pytest

from timegraft import distances


def _pairwise(seqs, **kw):
    n = len(seqs)
    out = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            out[i, j] = out[j, i] = distances.kmer(seqs[i], seqs[j], **kw)
    return out


def test_kmer_matrix_equals_pairwise_kmer():
    # #112: gaps, ambiguity codes, identical sequences, and a pair with no shared k-mers
    seqs = [
        "ACGTACGTTAGCATGCAAGT",
        "ACGT-ACGTTAGC--ATGCAAGT",     # the first with gaps: identical k-mers
        "ACGTNCGTTAGCATGCRAGT",        # ambiguity codes break k-mers
        "TTTTTTTTTTGGGGGGGGGG",        # no k-mer shared with the others
        "ACGTACGTTAGCATGGAAGTCC",
    ]
    for k in (4, 8):
        got = distances.kmer_matrix(seqs, k=k)
        assert np.array_equal(got, _pairwise(seqs, k=k))  # bit for bit, not approximately
        assert np.array_equal(distances.matrix(seqs, method="kmer", k=k), got)
    assert distances.kmer_matrix(seqs, k=8)[0, 3] == distances.DEFAULT_MAX_DISTANCE
    assert distances.kmer_matrix(seqs, k=8)[0, 1] == 0.0
    capped = distances.kmer_matrix(seqs, k=8, max_distance=0.1)
    assert np.array_equal(capped, _pairwise(seqs, k=8, max_distance=0.1))


def test_kmer_matrix_random_sequences_bit_for_bit():
    rng = np.random.default_rng(112)
    base = "".join(rng.choice(list("ACGT"), 300))
    seqs = []
    for _ in range(30):
        s = list(base)
        for i in rng.choice(300, 25, replace=False):
            s[i] = rng.choice(list("ACGTN-"))
        seqs.append("".join(s))
    assert np.array_equal(distances.kmer_matrix(seqs, k=8), _pairwise(seqs, k=8))
    # without the dense matrix (large inputs), from the k-mer sets: the same numbers
    assert np.array_equal(distances.kmer_matrix(seqs, k=8, dense_cells=0), _pairwise(seqs, k=8))


def test_kmer_matrix_edge_cases():
    assert distances.kmer_matrix([], k=8).shape == (0, 0)
    assert np.array_equal(distances.kmer_matrix(["ACGTACGTAC"], k=8), np.zeros((1, 1)))
    with pytest.raises(ValueError):
        distances.kmer_matrix(["ACGTACGTAC", "ACG"], k=8)  # shorter than k, as kmer() raises
    with pytest.raises(ValueError):
        distances.kmer_matrix(["ACGTACGTAC", "NNNNNNNNNNNN"], k=8)  # no valid k-mer


def test_kmer_matrix_beyond_integer_codes():
    # k above 31 would overflow the base-4 codes: 'A' * 33 and 'C' + 'A' * 32 would both be 0 (review of #117)
    seqs = ["A" * 33, "C" + "A" * 32, "A" * 40]
    for k in (31, 32, 33):
        assert np.array_equal(distances.kmer_matrix(seqs, k=k), _pairwise(seqs, k=k))
    assert distances.kmer_matrix(seqs, k=33)[0, 1] == distances.DEFAULT_MAX_DISTANCE
    assert distances.kmer_matrix(seqs, k=33)[0, 2] == 0.0
    with pytest.raises(ValueError):
        distances.kmer_matrix(["A" * 40, "A" * 20], k=33)


def test_k2p_pairs_without_a_common_site_get_the_maximum_distance():
    # two fragments of a barcode that do not overlap, as in a large genus of BOLD (#150)
    from timegraft import distances
    a = "ACGTACGTAC" + "-" * 10
    b = "-" * 10 + "ACGTACGTAC"
    c = "ACGTACGTACACGTACGTAC"
    assert distances.k2p(a, b) == distances.DEFAULT_MAX_DISTANCE
    with pytest.warns(UserWarning, match="1 of 3 pairs"):
        m = distances.k2p_matrix([a, b, c])
    assert m[0, 1] == m[1, 0] == distances.DEFAULT_MAX_DISTANCE
    assert m[0, 2] == distances.k2p(a, c) == 0.0 and m[1, 2] == distances.k2p(b, c)
