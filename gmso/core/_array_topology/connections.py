"""Vectorized connection enumeration and nonbonded pair list generation.

These helpers operate directly on integer index arrays so topologies with
millions of sites can enumerate angles, dihedrals, impropers, and 1-2/1-3/1-4
pairs without creating Python graph or site objects.
"""

from __future__ import annotations

import numpy as np
from scipy.sparse import coo_matrix


def _stack_or_empty(chunks: list[np.ndarray], width: int) -> np.ndarray:
    """Stack a list of (K, width) int32 arrays, or return an empty (0, width) array."""
    if not chunks:
        return np.empty((0, width), dtype=np.int32)
    return np.ascontiguousarray(np.vstack(chunks), dtype=np.int32)


def _build_adjacency_csr(
    n_sites: int, u_arr: np.ndarray, v_arr: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build a sorted, deduplicated symmetric CSR adjacency list from bond endpoints."""
    rows = np.concatenate([u_arr, v_arr])
    cols = np.concatenate([v_arr, u_arr])
    adj = coo_matrix(
        (np.ones(rows.shape[0], dtype=np.int8), (rows, cols)),
        shape=(n_sites, n_sites),
    ).tocsr()
    adj.sum_duplicates()
    adj.sort_indices()

    indptr = adj.indptr
    indices = adj.indices.astype(np.int32, copy=False)
    degrees = np.diff(indptr)
    return indptr, indices, degrees


def _enumerate_angles_and_impropers(
    indptr: np.ndarray, indices: np.ndarray, degrees: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Enumerate all angles (i-j-k) and impropers (center; a, b, c) grouped by node degree."""
    angle_chunks: list[np.ndarray] = []
    improper_chunks: list[np.ndarray] = []

    for deg_val in np.unique(degrees):
        deg = int(deg_val)
        if deg < 2:
            continue
        nodes = np.flatnonzero(degrees == deg).astype(np.int32)
        neighbors = indices[indptr[nodes, None] + np.arange(deg, dtype=np.int32)]

        for a in range(deg):
            for b in range(a + 1, deg):
                angle_chunks.append(
                    np.column_stack((neighbors[:, a], nodes, neighbors[:, b]))
                )

        if deg >= 3:
            for a in range(deg):
                for b in range(a + 1, deg):
                    for c in range(b + 1, deg):
                        improper_chunks.append(
                            np.column_stack(
                                (
                                    nodes,
                                    neighbors[:, a],
                                    neighbors[:, b],
                                    neighbors[:, c],
                                )
                            )
                        )

    return _stack_or_empty(angle_chunks, 3), _stack_or_empty(improper_chunks, 4)


def _unique_undirected_edges(
    n_sites: int,
    u_arr: np.ndarray,
    v_arr: np.ndarray,
    degrees: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Return unique undirected bonds (lo < hi) where both endpoints have degree >= 2."""
    lo = np.minimum(u_arr, v_arr)
    hi = np.maximum(u_arr, v_arr)
    keep = (degrees[lo] >= 2) & (degrees[hi] >= 2)
    lo = lo[keep]
    hi = hi[keep]
    if lo.size == 0:
        return lo, hi

    # Combine each (lo, hi) pair into one int64 key for fast 1D deduplication.
    edge_keys = lo.astype(np.int64) * int(n_sites) + hi.astype(np.int64)
    _, unique_idx = np.unique(edge_keys, return_index=True)
    return lo[unique_idx], hi[unique_idx]


def _enumerate_dihedrals(
    indptr: np.ndarray,
    indices: np.ndarray,
    degrees: np.ndarray,
    lo: np.ndarray,
    hi: np.ndarray,
) -> np.ndarray:
    """Enumerate all proper dihedrals (i-j-k-l) across central bonds (j, k)."""
    if lo.size == 0:
        return np.empty((0, 4), dtype=np.int32)

    dihedral_chunks: list[np.ndarray] = []
    deg_j = degrees[lo]
    deg_k = degrees[hi]
    degree_stride = int(degrees.max()) + 1
    degree_pair_keys = deg_j.astype(np.int64) * degree_stride + deg_k.astype(np.int64)

    for pair_key in np.unique(degree_pair_keys):
        mask = degree_pair_keys == pair_key
        j_nodes = lo[mask]
        k_nodes = hi[mask]
        dj, dk = divmod(int(pair_key), degree_stride)

        j_neighbors = indices[indptr[j_nodes, None] + np.arange(dj, dtype=np.int32)]
        k_neighbors = indices[indptr[k_nodes, None] + np.arange(dk, dtype=np.int32)]

        for a in range(dj):
            i_col = j_neighbors[:, a]
            valid_i = i_col != k_nodes
            for b in range(dk):
                l_col = k_neighbors[:, b]
                valid = valid_i & (l_col != j_nodes) & (l_col != i_col)
                if np.any(valid):
                    dihedral_chunks.append(
                        np.column_stack(
                            (i_col[valid], j_nodes[valid], k_nodes[valid], l_col[valid])
                        )
                    )

    return _stack_or_empty(dihedral_chunks, 4)


def identify_connections(
    n_sites: int, bond_members: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Enumerate angles, dihedrals, and impropers from a bond index array.

    Parameters
    ----------
    n_sites : int
        Total number of sites in the topology.
    bond_members : np.ndarray
        Integer array of shape ``(n_bonds, 2)`` holding bonded site indices.

    Returns
    -------
    angles : np.ndarray
        Array of shape ``(n_angles, 3)`` with dtype ``int32``.
    dihedrals : np.ndarray
        Array of shape ``(n_dihedrals, 4)`` with dtype ``int32``.
    impropers : np.ndarray
        Array of shape ``(n_impropers, 4)`` with dtype ``int32``.
    """
    if n_sites == 0 or bond_members.shape[0] == 0:
        return (
            np.empty((0, 3), dtype=np.int32),
            np.empty((0, 4), dtype=np.int32),
            np.empty((0, 4), dtype=np.int32),
        )

    valid = bond_members[:, 0] != bond_members[:, 1]
    u_arr = bond_members[valid, 0]
    v_arr = bond_members[valid, 1]
    if u_arr.size == 0:
        return (
            np.empty((0, 3), dtype=np.int32),
            np.empty((0, 4), dtype=np.int32),
            np.empty((0, 4), dtype=np.int32),
        )

    indptr, indices, degrees = _build_adjacency_csr(n_sites, u_arr, v_arr)
    angles, impropers = _enumerate_angles_and_impropers(indptr, indices, degrees)
    lo, hi = _unique_undirected_edges(n_sites, u_arr, v_arr, degrees)
    dihedrals = _enumerate_dihedrals(indptr, indices, degrees, lo, hi)
    return angles, dihedrals, impropers


def _resolve_requested_pairs(
    scaling_factors: np.ndarray, refer_from_scaling_factor: bool
) -> tuple[bool, bool, bool]:
    """Determine which of 1-2, 1-3, and 1-4 pair lists should be built."""
    if not refer_from_scaling_factor:
        return True, True, True
    nb_scalings, coul_scalings = scaling_factors
    return (
        bool(nb_scalings[0] or coul_scalings[0]),
        bool(nb_scalings[1] or coul_scalings[1]),
        bool(nb_scalings[2] or coul_scalings[2]),
    )


def _sorted_pair_array(pair_set: set[tuple[int, int]]) -> np.ndarray:
    """Convert a set of index pairs into a sorted (N, 2) int32 array."""
    if not pair_set:
        return np.empty((0, 2), dtype=np.int32)
    return np.asarray(sorted(pair_set), dtype=np.int32)


def generate_pairs(
    bond_members: np.ndarray,
    angle_members: np.ndarray,
    dihedral_members: np.ndarray,
    scaling_factors: np.ndarray,
    refer_from_scaling_factor: bool = False,
) -> dict[str, np.ndarray]:
    """Generate sorted 1-2, 1-3, and 1-4 nonbonded pair index arrays.

    Pairs that already appear at a shorter topological distance (for example,
    1-3 or 1-4 pairs in small rings) are excluded from the longer-range list.
    """
    want_12, want_13, want_14 = _resolve_requested_pairs(
        scaling_factors, refer_from_scaling_factor
    )
    if not (want_12 or want_13 or want_14):
        return {}

    bond_set: set[tuple[int, int]] = set()
    for u_i, v_i in bond_members.tolist():
        bond_set.add((u_i, v_i) if u_i < v_i else (v_i, u_i))

    p13_set: set[tuple[int, int]] = set()
    if want_13 or want_14:
        for i, _j, k in angle_members.tolist():
            pair = (i, k) if i < k else (k, i)
            if pair not in bond_set:
                p13_set.add(pair)

    p14_set: set[tuple[int, int]] = set()
    if want_14:
        for i, _j, _k, l_i in dihedral_members.tolist():
            pair = (i, l_i) if i < l_i else (l_i, i)
            if pair not in bond_set and pair not in p13_set:
                p14_set.add(pair)

    result: dict[str, np.ndarray] = {}
    if want_12:
        result["pairs12"] = _sorted_pair_array(bond_set)
    if want_13:
        result["pairs13"] = _sorted_pair_array(p13_set)
    if want_14:
        result["pairs14"] = _sorted_pair_array(p14_set)
    return result
