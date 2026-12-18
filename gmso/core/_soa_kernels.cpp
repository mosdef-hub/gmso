// Fast CSR topology kernels for gmso.Topology.
// Compiled on demand with g++ -O3 -march=native -shared -fPIC.

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <unordered_map>
#include <vector>

namespace {

struct CsrGraph {
    int32_t n_sites;
    std::vector<int32_t> offsets;
    std::vector<int32_t> nbrs;
};

static inline bool csr_has_edge(
    const int32_t* offsets,
    const int32_t* nbrs,
    int32_t u,
    int32_t v
) {
    const int32_t start = offsets[u];
    const int32_t end = offsets[u + 1];
    // Degree is typically 1..4 in molecular graphs; linear scan is branch-friendly.
    for (int32_t idx = start; idx < end; ++idx) {
        const int32_t w = nbrs[idx];
        if (w == v) return true;
        if (w > v) return false;
    }
    return false;
}

static inline bool csr_has_common_neighbor(
    const int32_t* offsets,
    const int32_t* nbrs,
    int32_t u,
    int32_t v
) {
    int32_t i = offsets[u];
    const int32_t i_end = offsets[u + 1];
    int32_t j = offsets[v];
    const int32_t j_end = offsets[v + 1];
    while (i < i_end && j < j_end) {
        const int32_t a = nbrs[i];
        const int32_t b = nbrs[j];
        if (a == b) return true;
        if (a < b) {
            ++i;
        } else {
            ++j;
        }
    }
    return false;
}

static CsrGraph* build_csr_internal(
    int32_t n_sites,
    int32_t n_bonds,
    const int32_t* bond_members
) {
    auto* g = new CsrGraph();
    g->n_sites = n_sites;
    g->offsets.assign(static_cast<size_t>(n_sites) + 1, 0);

    // Count degrees (ignore self-loops).
    for (int32_t b = 0; b < n_bonds; ++b) {
        const int32_t u = bond_members[2 * b];
        const int32_t v = bond_members[2 * b + 1];
        if (u == v || u < 0 || v < 0 || u >= n_sites || v >= n_sites) continue;
        g->offsets[u + 1] += 1;
        g->offsets[v + 1] += 1;
    }

    // Prefix sum.
    for (int32_t i = 0; i < n_sites; ++i) {
        g->offsets[i + 1] += g->offsets[i];
    }

    g->nbrs.resize(static_cast<size_t>(g->offsets[n_sites]));
    std::vector<int32_t> cursor(g->offsets.begin(), g->offsets.end());

    for (int32_t b = 0; b < n_bonds; ++b) {
        const int32_t u = bond_members[2 * b];
        const int32_t v = bond_members[2 * b + 1];
        if (u == v || u < 0 || v < 0 || u >= n_sites || v >= n_sites) continue;
        g->nbrs[cursor[u]++] = v;
        g->nbrs[cursor[v]++] = u;
    }

    // Sort and deduplicate each adjacency list so it matches dict[int, set[int]].
    int32_t write_pos = 0;
    for (int32_t i = 0; i < n_sites; ++i) {
        const int32_t start = g->offsets[i];
        const int32_t end = g->offsets[i + 1];
        g->offsets[i] = write_pos;
        if (end > start) {
            std::sort(g->nbrs.begin() + start, g->nbrs.begin() + end);
            int32_t prev = g->nbrs[start];
            g->nbrs[write_pos++] = prev;
            for (int32_t k = start + 1; k < end; ++k) {
                const int32_t cur = g->nbrs[k];
                if (cur != prev) {
                    g->nbrs[write_pos++] = cur;
                    prev = cur;
                }
            }
        }
    }
    g->offsets[n_sites] = write_pos;
    g->nbrs.resize(static_cast<size_t>(write_pos));
    return g;
}

struct Dihedral4 {
    int32_t a, b, c, d;
};

struct PairsHandle {
    std::vector<uint64_t> pairs12;
    std::vector<uint64_t> pairs13;
    std::vector<uint64_t> pairs14;
};

struct TypeTableHandle {
    std::vector<uint64_t> unique_keys;
};

}  // namespace

extern "C" {

void* build_csr_and_count(
    int32_t n_sites,
    int32_t n_bonds,
    const int32_t* bond_members,
    int64_t* out_n_angles,
    int64_t* out_n_dihedrals,
    int64_t* out_n_impropers
) {
    CsrGraph* g = build_csr_internal(n_sites, n_bonds, bond_members);
    const int32_t* offsets = g->offsets.data();
    const int32_t* nbrs = g->nbrs.data();

    int64_t n_angles = 0;
    int64_t n_impropers = 0;
    int64_t n_dihedrals = 0;

    for (int32_t b = 0; b < n_sites; ++b) {
        const int32_t b_start = offsets[b];
        const int32_t b_end = offsets[b + 1];
        const int64_t deg = b_end - b_start;
        if (deg >= 2) {
            n_angles += deg * (deg - 1) / 2;
        }
        if (deg >= 3) {
            n_impropers += deg * (deg - 1) * (deg - 2) / 6;
        }
        for (int32_t ic = b_start; ic < b_end; ++ic) {
            const int32_t c = nbrs[ic];
            if (c <= b) continue;
            const int32_t c_start = offsets[c];
            const int32_t c_end = offsets[c + 1];
            for (int32_t ia = b_start; ia < b_end; ++ia) {
                const int32_t a = nbrs[ia];
                if (a == c) continue;
                for (int32_t id = c_start; id < c_end; ++id) {
                    const int32_t d = nbrs[id];
                    if (d == b || d == a) continue;
                    n_dihedrals += 1;
                }
            }
        }
    }

    *out_n_angles = n_angles;
    *out_n_dihedrals = n_dihedrals;
    *out_n_impropers = n_impropers;
    return static_cast<void*>(g);
}

void fill_connections_and_free(
    void* handle,
    int32_t* out_angles,
    int32_t* out_dihedrals,
    int32_t* out_impropers,
    int64_t n_dihedrals
) {
    auto* g = static_cast<CsrGraph*>(handle);
    const int32_t n_sites = g->n_sites;
    const int32_t* offsets = g->offsets.data();
    const int32_t* nbrs = g->nbrs.data();

    int64_t a_pos = 0;
    int64_t i_pos = 0;
    int64_t d_pos = 0;

    for (int32_t b = 0; b < n_sites; ++b) {
        const int32_t b_start = offsets[b];
        const int32_t b_end = offsets[b + 1];
        const int32_t deg = b_end - b_start;

        // Angles: (a, b, c) with a < c, ordered by (b, a, c).
        if (deg >= 2 && out_angles != nullptr) {
            for (int32_t i = b_start; i < b_end - 1; ++i) {
                const int32_t a = nbrs[i];
                for (int32_t j = i + 1; j < b_end; ++j) {
                    out_angles[a_pos++] = a;
                    out_angles[a_pos++] = b;
                    out_angles[a_pos++] = nbrs[j];
                }
            }
        }

        // Impropers: (central, b1, b2, b3) with b1 < b2 < b3, ordered by (central, b1, b2, b3).
        if (deg >= 3 && out_impropers != nullptr) {
            for (int32_t i = b_start; i < b_end - 2; ++i) {
                const int32_t b1 = nbrs[i];
                for (int32_t j = i + 1; j < b_end - 1; ++j) {
                    const int32_t b2 = nbrs[j];
                    for (int32_t k = j + 1; k < b_end; ++k) {
                        out_impropers[i_pos++] = b;
                        out_impropers[i_pos++] = b1;
                        out_impropers[i_pos++] = b2;
                        out_impropers[i_pos++] = nbrs[k];
                    }
                }
            }
        }

        // Dihedrals: (a, b, c, d) with a < d.
        if (out_dihedrals != nullptr) {
            for (int32_t ic = b_start; ic < b_end; ++ic) {
                const int32_t c = nbrs[ic];
                if (c <= b) continue;
                const int32_t c_start = offsets[c];
                const int32_t c_end = offsets[c + 1];
                for (int32_t ia = b_start; ia < b_end; ++ia) {
                    const int32_t a = nbrs[ia];
                    if (a == c) continue;
                    for (int32_t id = c_start; id < c_end; ++id) {
                        const int32_t d = nbrs[id];
                        if (d == b || d == a) continue;
                        if (a < d) {
                            out_dihedrals[d_pos++] = a;
                            out_dihedrals[d_pos++] = b;
                            out_dihedrals[d_pos++] = c;
                            out_dihedrals[d_pos++] = d;
                        } else {
                            out_dihedrals[d_pos++] = d;
                            out_dihedrals[d_pos++] = c;
                            out_dihedrals[d_pos++] = b;
                            out_dihedrals[d_pos++] = a;
                        }
                    }
                }
            }
        }
    }

    delete g;

    // Sort dihedrals in-place by GMSO key (x[1], x[2], x[0], x[3]).
    if (out_dihedrals != nullptr && n_dihedrals > 1) {
        auto* d_arr = reinterpret_cast<Dihedral4*>(out_dihedrals);
        std::sort(
            d_arr,
            d_arr + n_dihedrals,
            [](const Dihedral4& x, const Dihedral4& y) {
                if (x.b != y.b) return x.b < y.b;
                if (x.c != y.c) return x.c < y.c;
                if (x.a != y.a) return x.a < y.a;
                return x.d < y.d;
            }
        );
    }
}

void* compute_pairs_csr(
    int32_t n_sites,
    int32_t n_bonds,
    const int32_t* bond_members,
    int64_t n_angles,
    const int32_t* angle_members,
    int64_t n_dihedrals,
    const int32_t* dihedral_members,
    int32_t want_12,
    int32_t want_13,
    int32_t want_14,
    int64_t* out_n12,
    int64_t* out_n13,
    int64_t* out_n14
) {
    auto* ph = new PairsHandle();

    if (want_12 && n_bonds > 0) {
        ph->pairs12.reserve(static_cast<size_t>(n_bonds));
        for (int32_t i = 0; i < n_bonds; ++i) {
            int32_t u = bond_members[2 * i];
            int32_t v = bond_members[2 * i + 1];
            if (u > v) std::swap(u, v);
            ph->pairs12.push_back(
                (static_cast<uint64_t>(static_cast<uint32_t>(u)) << 32) |
                static_cast<uint64_t>(static_cast<uint32_t>(v))
            );
        }
        std::sort(ph->pairs12.begin(), ph->pairs12.end());
    }

    CsrGraph* g = nullptr;
    if ((want_13 && n_angles > 0) || (want_14 && n_dihedrals > 0)) {
        g = build_csr_internal(n_sites, n_bonds, bond_members);
    }

    if (want_13 && n_angles > 0) {
        const int32_t* offsets = g->offsets.data();
        const int32_t* nbrs = g->nbrs.data();
        ph->pairs13.reserve(static_cast<size_t>(n_angles));
        for (int64_t i = 0; i < n_angles; ++i) {
            int32_t u = angle_members[3 * i];
            int32_t v = angle_members[3 * i + 2];
            if (u == v) continue;
            if (csr_has_edge(offsets, nbrs, u, v)) continue;
            if (u > v) std::swap(u, v);
            ph->pairs13.push_back(
                (static_cast<uint64_t>(static_cast<uint32_t>(u)) << 32) |
                static_cast<uint64_t>(static_cast<uint32_t>(v))
            );
        }
        std::sort(ph->pairs13.begin(), ph->pairs13.end());
        ph->pairs13.erase(
            std::unique(ph->pairs13.begin(), ph->pairs13.end()),
            ph->pairs13.end()
        );
    }

    if (want_14 && n_dihedrals > 0) {
        const int32_t* offsets = g->offsets.data();
        const int32_t* nbrs = g->nbrs.data();
        ph->pairs14.reserve(static_cast<size_t>(n_dihedrals));
        for (int64_t i = 0; i < n_dihedrals; ++i) {
            int32_t u = dihedral_members[4 * i];
            int32_t v = dihedral_members[4 * i + 3];
            if (u == v) continue;
            if (csr_has_edge(offsets, nbrs, u, v)) continue;
            if (csr_has_common_neighbor(offsets, nbrs, u, v)) continue;
            if (u > v) std::swap(u, v);
            ph->pairs14.push_back(
                (static_cast<uint64_t>(static_cast<uint32_t>(u)) << 32) |
                static_cast<uint64_t>(static_cast<uint32_t>(v))
            );
        }
        std::sort(ph->pairs14.begin(), ph->pairs14.end());
        ph->pairs14.erase(
            std::unique(ph->pairs14.begin(), ph->pairs14.end()),
            ph->pairs14.end()
        );
    }

    delete g;

    *out_n12 = static_cast<int64_t>(ph->pairs12.size());
    *out_n13 = static_cast<int64_t>(ph->pairs13.size());
    *out_n14 = static_cast<int64_t>(ph->pairs14.size());
    return static_cast<void*>(ph);
}

void unpack_pairs_and_free(
    void* handle,
    int32_t* out_12,
    int32_t* out_13,
    int32_t* out_14
) {
    auto* ph = static_cast<PairsHandle*>(handle);
    if (out_12 != nullptr) {
        for (size_t i = 0; i < ph->pairs12.size(); ++i) {
            const uint64_t packed = ph->pairs12[i];
            out_12[2 * i] = static_cast<int32_t>(packed >> 32);
            out_12[2 * i + 1] = static_cast<int32_t>(packed & 0xFFFFFFFFu);
        }
    }
    if (out_13 != nullptr) {
        for (size_t i = 0; i < ph->pairs13.size(); ++i) {
            const uint64_t packed = ph->pairs13[i];
            out_13[2 * i] = static_cast<int32_t>(packed >> 32);
            out_13[2 * i + 1] = static_cast<int32_t>(packed & 0xFFFFFFFFu);
        }
    }
    if (out_14 != nullptr) {
        for (size_t i = 0; i < ph->pairs14.size(); ++i) {
            const uint64_t packed = ph->pairs14[i];
            out_14[2 * i] = static_cast<int32_t>(packed >> 32);
            out_14[2 * i + 1] = static_cast<int32_t>(packed & 0xFFFFFFFFu);
        }
    }
    delete ph;
}

// Orient connections according to GMSO sort_connection_members and assign dense type IDs.
// kind: 0=bond(2), 1=angle(3), 2=dihedral(4), 3=improper(4).
// site_key_ids[site] must be in [0, 65535] and ordered by GMSO's _natural_sort_key.
void* orient_and_type_connections(
    int32_t kind,
    int64_t n_conn,
    const int32_t* members,
    const int32_t* site_key_ids,
    int32_t* out_groups,
    int32_t* out_typeids,
    int64_t* out_n_unique
) {
    auto* th = new TypeTableHandle();
    std::unordered_map<uint64_t, int32_t> key_to_id;
    key_to_id.reserve(64);

    if (kind == 0) {
        // Bond / Pair: (s0, s1) with key[s0] <= key[s1]
        for (int64_t i = 0; i < n_conn; ++i) {
            int32_t s0 = members[2 * i];
            int32_t s1 = members[2 * i + 1];
            int32_t k0 = site_key_ids[s0];
            int32_t k1 = site_key_ids[s1];
            if (k0 > k1) {
                std::swap(s0, s1);
                std::swap(k0, k1);
            }
            out_groups[2 * i] = s0;
            out_groups[2 * i + 1] = s1;
            const uint64_t packed = (static_cast<uint64_t>(k0) << 16) | static_cast<uint64_t>(k1);
            auto it = key_to_id.find(packed);
            if (it == key_to_id.end()) {
                const int32_t tid = static_cast<int32_t>(th->unique_keys.size());
                key_to_id.emplace(packed, tid);
                th->unique_keys.push_back(packed);
                out_typeids[i] = tid;
            } else {
                out_typeids[i] = it->second;
            }
        }
    } else if (kind == 1) {
        // Angle: (s0, s1, s2) with key[s0] <= key[s2]
        for (int64_t i = 0; i < n_conn; ++i) {
            int32_t s0 = members[3 * i];
            const int32_t s1 = members[3 * i + 1];
            int32_t s2 = members[3 * i + 2];
            int32_t k0 = site_key_ids[s0];
            const int32_t k1 = site_key_ids[s1];
            int32_t k2 = site_key_ids[s2];
            if (k0 > k2) {
                std::swap(s0, s2);
                std::swap(k0, k2);
            }
            out_groups[3 * i] = s0;
            out_groups[3 * i + 1] = s1;
            out_groups[3 * i + 2] = s2;
            const uint64_t packed =
                (static_cast<uint64_t>(k0) << 32) |
                (static_cast<uint64_t>(k1) << 16) |
                static_cast<uint64_t>(k2);
            auto it = key_to_id.find(packed);
            if (it == key_to_id.end()) {
                const int32_t tid = static_cast<int32_t>(th->unique_keys.size());
                key_to_id.emplace(packed, tid);
                th->unique_keys.push_back(packed);
                out_typeids[i] = tid;
            } else {
                out_typeids[i] = it->second;
            }
        }
    } else if (kind == 2) {
        // Dihedral: (s0, s1, s2, s3) reversed if k1 > k2 or (k1 == k2 and k0 > k3)
        for (int64_t i = 0; i < n_conn; ++i) {
            int32_t s0 = members[4 * i];
            int32_t s1 = members[4 * i + 1];
            int32_t s2 = members[4 * i + 2];
            int32_t s3 = members[4 * i + 3];
            int32_t k0 = site_key_ids[s0];
            int32_t k1 = site_key_ids[s1];
            int32_t k2 = site_key_ids[s2];
            int32_t k3 = site_key_ids[s3];
            if (k1 > k2 || (k1 == k2 && k0 > k3)) {
                std::swap(s0, s3);
                std::swap(s1, s2);
                std::swap(k0, k3);
                std::swap(k1, k2);
            }
            out_groups[4 * i] = s0;
            out_groups[4 * i + 1] = s1;
            out_groups[4 * i + 2] = s2;
            out_groups[4 * i + 3] = s3;
            const uint64_t packed =
                (static_cast<uint64_t>(k0) << 48) |
                (static_cast<uint64_t>(k1) << 32) |
                (static_cast<uint64_t>(k2) << 16) |
                static_cast<uint64_t>(k3);
            auto it = key_to_id.find(packed);
            if (it == key_to_id.end()) {
                const int32_t tid = static_cast<int32_t>(th->unique_keys.size());
                key_to_id.emplace(packed, tid);
                th->unique_keys.push_back(packed);
                out_typeids[i] = tid;
            } else {
                out_typeids[i] = it->second;
            }
        }
    } else if (kind == 3) {
        // Improper: (s0, s1, s2, s3) with (s1, s2, s3) stably sorted by key
        for (int64_t i = 0; i < n_conn; ++i) {
            const int32_t s0 = members[4 * i];
            int32_t s1 = members[4 * i + 1];
            int32_t s2 = members[4 * i + 2];
            int32_t s3 = members[4 * i + 3];
            const int32_t k0 = site_key_ids[s0];
            int32_t k1 = site_key_ids[s1];
            int32_t k2 = site_key_ids[s2];
            int32_t k3 = site_key_ids[s3];
            // Stable 3-element insertion sort
            if (k1 > k2) {
                std::swap(s1, s2);
                std::swap(k1, k2);
            }
            if (k2 > k3) {
                std::swap(s2, s3);
                std::swap(k2, k3);
                if (k1 > k2) {
                    std::swap(s1, s2);
                    std::swap(k1, k2);
                }
            }
            out_groups[4 * i] = s0;
            out_groups[4 * i + 1] = s1;
            out_groups[4 * i + 2] = s2;
            out_groups[4 * i + 3] = s3;
            const uint64_t packed =
                (static_cast<uint64_t>(k0) << 48) |
                (static_cast<uint64_t>(k1) << 32) |
                (static_cast<uint64_t>(k2) << 16) |
                static_cast<uint64_t>(k3);
            auto it = key_to_id.find(packed);
            if (it == key_to_id.end()) {
                const int32_t tid = static_cast<int32_t>(th->unique_keys.size());
                key_to_id.emplace(packed, tid);
                th->unique_keys.push_back(packed);
                out_typeids[i] = tid;
            } else {
                out_typeids[i] = it->second;
            }
        }
    }

    *out_n_unique = static_cast<int64_t>(th->unique_keys.size());
    return static_cast<void*>(th);
}

void unpack_type_table_and_free(
    void* handle,
    uint64_t* out_unique_keys
) {
    auto* th = static_cast<TypeTableHandle*>(handle);
    if (out_unique_keys != nullptr && !th->unique_keys.empty()) {
        std::memcpy(
            out_unique_keys,
            th->unique_keys.data(),
            th->unique_keys.size() * sizeof(uint64_t)
        );
    }
    delete th;
}

}  // extern "C"
