"""Parity, mutation, and 5M-bead scaling tests for columnar gmso.Topology."""

import gc
import resource
import time

import mbuild as mb
import numpy as np
import pytest
import unyt as u

import gmso
from gmso.external.convert_hoomd import to_gsd_snapshot


def _extract_compound_arrays(comp: mb.Compound) -> dict:
    """Extract a flat template dictionary from an mBuild Compound."""
    particles = list(comp.particles())
    idx = {p: i for i, p in enumerate(particles)}
    names = []
    name_to_id = {}
    name_ids = np.empty(len(particles), dtype=np.uint16)
    elements = np.zeros(len(particles), dtype=np.uint8)
    masses = np.full(len(particles), np.nan, dtype=np.float32)
    charges = np.full(len(particles), np.nan, dtype=np.float32)

    for i, part in enumerate(particles):
        pname = part.name or "Atom"
        nid = name_to_id.get(pname)
        if nid is None:
            nid = len(names)
            names.append(pname)
            name_to_id[pname] = nid
        name_ids[i] = nid
        if part.element is not None:
            elements[i] = part.element.atomic_number
        if part.mass:
            masses[i] = np.float32(part.mass)
        elif part.element is not None:
            masses[i] = np.float32(part.element.mass)
        else:
            masses[i] = np.float32(1.0)
        if part.charge:
            charges[i] = np.float32(part.charge)
        else:
            charges[i] = np.float32(0.0)

    bonds_raw = list(comp.bonds())
    if bonds_raw:
        bonds = np.array([(idx[a], idx[b]) for a, b in bonds_raw], dtype=np.int32)
    else:
        bonds = np.empty((0, 2), dtype=np.int32)

    return {
        "positions": np.ascontiguousarray(comp.xyz, dtype=np.float64),
        "names": names,
        "name_ids": name_ids,
        "elements": elements,
        "masses": masses,
        "charges": charges,
        "bonds": bonds,
    }


def _make_linear_chain(n_beads: int = 8) -> mb.Compound:
    """Build a linear CG chain."""
    comp = mb.Compound(name="cg_linear")
    beads = []
    for i in range(n_beads):
        bname = "_A" if i in (0, n_beads - 1) else "_B"
        b = mb.Compound(name=bname, pos=[float(i) * 0.4, 0.0, 0.0], element=None)
        comp.add(b)
        if beads:
            comp.add_bond((beads[-1], b))
        beads.append(b)
    comp.box = mb.Box([10.0, 10.0, 10.0])
    return comp


def _make_branched_comb() -> mb.Compound:
    """Build a branched comb CG polymer (backbone _B with side-chain _A arms)."""
    comp = mb.Compound(name="cg_comb")
    backbone = []
    for i in range(6):
        b = mb.Compound(name="_B", pos=[float(i), 0.0, 0.0], element=None)
        comp.add(b)
        if backbone:
            comp.add_bond((backbone[-1], b))
        backbone.append(b)
    for i in (1, 3, 4):
        prev = backbone[i]
        for s in range(1, 3):
            side = mb.Compound(name="_A", pos=[float(i), float(s), 0.0], element=None)
            comp.add(side)
            comp.add_bond((prev, side))
            prev = side
    comp.box = mb.Box([10.0, 10.0, 10.0])
    return comp


def _make_cg_dendrimer(generations: int = 3) -> mb.Compound:
    """Build a degree-3 coarse-grained dendrimer mBuild Compound."""
    comp = mb.Compound(name=f"cg_dendrimer_g{generations}")
    core = mb.Compound(name="_C", pos=[0.0, 0.0, 0.0], element=None)
    comp.add(core)
    frontier = [core]
    idx = 1
    for gen in range(1, generations + 1):
        next_frontier = []
        n_children = 3 if gen == 1 else 2
        bname = "_B" if gen < generations else "_A"
        for parent in frontier:
            for branch in range(n_children):
                pos = parent.pos + np.array([0.5 * gen, 0.3 * (branch + 1), 0.1 * idx])
                bead = mb.Compound(name=bname, pos=pos, element=None)
                comp.add(bead)
                comp.add_bond((parent, bead))
                next_frontier.append(bead)
                idx += 1
        frontier = next_frontier
    comp.box = mb.Box([15.0, 15.0, 15.0])
    return comp


def _make_cyclic_ring(n_beads: int = 6) -> mb.Compound:
    """Build a cyclic ring compound with bonds."""
    comp = mb.Compound(name=f"ring{n_beads}")
    beads = []
    for i in range(n_beads):
        angle = 2.0 * np.pi * i / n_beads
        b = mb.Compound(
            name="C",
            pos=[0.15 * np.cos(angle), 0.15 * np.sin(angle), 0.0],
            element="C",
        )
        comp.add(b)
        beads.append(b)
    for i in range(n_beads):
        comp.add_bond((beads[i], beads[(i + 1) % n_beads]))
    comp.box = mb.Box([5.0, 5.0, 5.0])
    return comp


def _make_random_copolymer(length: int = 16, seed: int = 42) -> mb.Compound:
    """Build a heterogeneous random _A/_B/_C copolymer chain."""
    rng = np.random.default_rng(seed)
    alphabet = ["_A", "_B", "_C"]
    seq = rng.choice(alphabet, size=length)
    comp = mb.Compound(name="random_copolymer")
    beads = []
    for i, bname in enumerate(seq):
        b = mb.Compound(
            name=str(bname),
            pos=[float(i) * 0.35, 0.1 * (i % 3), 0.0],
            element=None,
        )
        comp.add(b)
        if beads:
            comp.add_bond((beads[-1], b))
        beads.append(b)
    comp.box = mb.Box([12.0, 12.0, 12.0])
    return comp


def _make_mixture() -> mb.Compound:
    """Build a multi-component mixture of comb, dendrimer, ring, and random copolymer."""
    mix = mb.Compound(name="mixture")
    parts = [
        _make_linear_chain(6),
        _make_branched_comb(),
        _make_cg_dendrimer(generations=2),
        _make_cyclic_ring(5),
        _make_random_copolymer(10, seed=7),
    ]
    for idx, part in enumerate(parts):
        part.translate([0.0, 0.0, float(idx) * 2.0])
        mix.add(part)
    mix.box = mb.Box([20.0, 20.0, 20.0])
    return mix


def _assert_snapshot_parity(ref_snap, soa_snap, check_pairs: bool = True):
    assert soa_snap.particles.N == ref_snap.particles.N
    assert list(soa_snap.particles.types) == list(ref_snap.particles.types)
    assert np.array_equal(soa_snap.particles.typeid, ref_snap.particles.typeid)
    assert np.allclose(
        soa_snap.particles.position, ref_snap.particles.position, atol=1e-6
    )
    assert np.allclose(soa_snap.particles.mass, ref_snap.particles.mass, atol=1e-5)
    assert np.allclose(soa_snap.particles.charge, ref_snap.particles.charge, atol=1e-5)

    attrs = ["bonds", "angles", "dihedrals", "impropers"]
    if check_pairs:
        attrs.append("pairs")

    for attr in attrs:
        ref_grp = getattr(ref_snap, attr)
        soa_grp = getattr(soa_snap, attr)
        assert soa_grp.N == ref_grp.N, f"{attr}.N mismatch: {soa_grp.N} != {ref_grp.N}"
        if ref_grp.N == 0:
            continue
        assert set(soa_grp.types) == set(ref_grp.types)

        def _canon(g):
            t = tuple(int(x) for x in g)
            if attr == "impropers":
                return (t[0],) + tuple(sorted(t[1:]))
            return min(t, t[::-1])

        ref_pairs = sorted(
            (_canon(g), ref_grp.types[int(t)])
            for g, t in zip(ref_grp.group, ref_grp.typeid)
        )
        soa_pairs = sorted(
            (_canon(g), soa_grp.types[int(t)])
            for g, t in zip(soa_grp.group, soa_grp.typeid)
        )
        assert soa_pairs == ref_pairs, f"{attr} group/type mismatch"


def test_no_standalone_soa_topology_class():
    """Columnar storage lives directly inside gmso.Topology, with no separate class."""
    assert not hasattr(gmso, "SoATopology")


@pytest.mark.parametrize("pure_python", [False, True], ids=["cpp", "pure_py"])
@pytest.mark.parametrize(
    "builder",
    [
        _make_linear_chain,
        _make_branched_comb,
        _make_cg_dendrimer,
        _make_cyclic_ring,
        _make_random_copolymer,
        _make_mixture,
    ],
    ids=[
        "linear_chain",
        "branched_comb",
        "g3_dendrimer",
        "cyclic_ring",
        "random_copolymer",
        "multi_component_mixture",
    ],
)
def test_inplace_topology_parity_arbitrary_graphs(monkeypatch, pure_python, builder):
    """Topology.from_arrays matches Topology.from_mbuild on all topology classes."""
    if pure_python:
        monkeypatch.setenv("GMSO_SOA_PURE_PYTHON", "1")
    else:
        monkeypatch.delenv("GMSO_SOA_PURE_PYTHON", raising=False)

    comp = builder()
    ref_top = gmso.Topology.from_mbuild(comp)
    for site in ref_top.sites:
        if site.mass is None:
            site.mass = 1.0 * u.amu
        if site.charge is None:
            site.charge = 0.0 * u.elementary_charge
    ref_top.identify_connections()

    arrs = _extract_compound_arrays(comp)
    soa_top = gmso.Topology.from_arrays(
        positions=arrs["positions"],
        bond_members=arrs["bonds"],
        name_ids=arrs["name_ids"],
        name_table=arrs["names"],
        masses=arrs["masses"],
        charges=arrs["charges"],
        atomic_numbers=arrs["elements"],
        box=ref_top.box,
        periodicity=comp.periodicity,
    )
    assert soa_top._soa is not None
    soa_top.identify_connections()

    assert soa_top.n_sites == ref_top.n_sites
    assert soa_top.n_bonds == ref_top.n_bonds
    assert soa_top.n_angles == ref_top.n_angles
    assert soa_top.n_dihedrals == ref_top.n_dihedrals
    assert soa_top.n_impropers == ref_top.n_impropers
    assert soa_top.n_connections == ref_top.n_connections

    # Verify generate_pairs_lists parity (both all pairs and scaling-filtered).
    ref_pairs = ref_top.generate_pairs_lists()
    soa_pairs = soa_top.generate_pairs_lists(return_indices=True)
    for key in ("pairs12", "pairs13", "pairs14"):
        ref_idx = sorted(
            (ref_top.get_index(a), ref_top.get_index(b)) for a, b in ref_pairs[key]
        )
        soa_idx = sorted((int(a), int(b)) for a, b in soa_pairs[key])
        assert soa_idx == ref_idx

    # Verify GSD snapshot parity including special pairs.
    ref_snap, _ = to_gsd_snapshot(ref_top, parse_special_pairs=True)
    soa_snap, _ = to_gsd_snapshot(soa_top, parse_special_pairs=True)
    _assert_snapshot_parity(ref_snap, soa_snap, check_pairs=True)


@pytest.mark.parametrize("pure_python", [False, True], ids=["cpp", "pure_py"])
def test_from_replicated_arrays_mixed_topologies(monkeypatch, pure_python):
    """Topology.from_replicated_arrays stamps mixed dendrimer + comb + ring templates."""
    if pure_python:
        monkeypatch.setenv("GMSO_SOA_PURE_PYTHON", "1")
    else:
        monkeypatch.delenv("GMSO_SOA_PURE_PYTHON", raising=False)

    dend = _make_cg_dendrimer(generations=2)
    comb = _make_branched_comb()
    ring = _make_cyclic_ring(5)

    t_dend = _extract_compound_arrays(dend)
    t_comb = _extract_compound_arrays(comb)
    t_ring = _extract_compound_arrays(ring)

    top = gmso.Topology.from_replicated_arrays(
        [t_dend, t_comb, t_ring],
        [3, 2, 4],
        box=gmso.Box([20.0, 20.0, 20.0]),
    )
    assert isinstance(top, gmso.Topology)
    assert top._soa is not None
    top.identify_connections()

    assert top.n_sites == (
        3 * dend.n_particles + 2 * comb.n_particles + 4 * ring.n_particles
    )
    assert top.n_bonds == 3 * dend.n_bonds + 2 * comb.n_bonds + 4 * ring.n_bonds

    snap, _ = to_gsd_snapshot(top, parse_special_pairs=True)
    assert snap.particles.N == top.n_sites
    assert snap.bonds.N == top.n_bonds
    assert snap.angles.N == top.n_angles
    assert snap.dihedrals.N == top.n_dihedrals
    assert snap.impropers.N == top.n_impropers
    assert sorted(snap.particles.types) == ["C", "_A", "_B", "_C"]


def test_proxy_and_structural_mutation_consistency():
    """Proxy edits stay columnar; structural mutations materialize cleanly."""
    top = gmso.Topology.from_arrays(
        positions=np.zeros((3, 3), dtype=np.float64),
        bond_members=np.array([[0, 1], [1, 2]], dtype=np.int32),
        names=["_A", "_B", "_A"],
        masses=np.ones(3, dtype=np.float32),
        charges=np.array([0.1, -0.2, 0.1], dtype=np.float32),
        box=gmso.Box([5.0, 5.0, 5.0]),
    )
    top.identify_connections()
    assert top._soa is not None
    assert top.nbytes > 0
    assert top.memory_report()["total_bytes_per_atom"] > 0

    # Proxy mutation updates backing arrays without materializing Pydantic objects.
    site1 = top.sites[1]
    assert top.get_index(site1) == 1
    site1.position = np.array([1.0, 2.0, 3.0]) * u.nm
    site1.charge = 0.5 * u.elementary_charge
    assert top._soa is not None
    assert np.allclose(top.positions[1].to_value(u.nm), [1.0, 2.0, 3.0])
    assert np.isclose(top.charges[1], 0.5)
    assert np.isclose(top.total_charge.to_value(u.elementary_charge), 0.7)

    # Structural mutation (add_site / add_connection) materializes cleanly.
    extra = gmso.Atom(
        name="_C",
        position=[4.0, 0.0, 0.0] * u.nm,
        mass=2.0 * u.amu,
        charge=-0.7 * u.elementary_charge,
    )
    top.add_site(extra)
    assert top._soa is None
    assert top.n_sites == 4
    assert top.n_bonds == 2
    assert top.n_angles == 1
    assert np.allclose(top.positions[1].to_value(u.nm), [1.0, 2.0, 3.0])
    assert np.isclose(top.total_charge.to_value(u.elementary_charge), 0.0, atol=1e-6)

    top.add_connection(gmso.Bond(connection_members=(top.sites[2], extra)))
    assert top.n_bonds == 3

    snap, _ = to_gsd_snapshot(top, parse_special_pairs=False)
    assert snap.particles.N == 4
    assert snap.bonds.N == 3


def _build_dendrimer_template(generations: int) -> dict:
    """Build a degree-3 dendrimer template directly in NumPy arrays."""
    bonds = []
    name_ids = [0]  # _C core
    frontier = [0]
    next_id = 1
    for gen in range(1, generations + 1):
        next_frontier = []
        n_children = 3 if gen == 1 else 2
        nid = 1 if gen < generations else 2  # _B interior, _A leaf
        for parent in frontier:
            for _ in range(n_children):
                bonds.append((parent, next_id))
                name_ids.append(nid)
                next_frontier.append(next_id)
                next_id += 1
        frontier = next_frontier
    n = len(name_ids)
    return {
        "positions": np.zeros((n, 3), dtype=np.float64),
        "names": ["_C", "_B", "_A"],
        "name_ids": np.asarray(name_ids, dtype=np.uint16),
        "elements": np.zeros(n, dtype=np.uint8),
        "masses": np.ones(n, dtype=np.float32),
        "charges": np.zeros(n, dtype=np.float32),
        "bonds": np.asarray(bonds, dtype=np.int32),
    }


def _build_comb_template(backbone_len: int = 50, side_len: int = 5) -> dict:
    """Build a branched comb template directly in NumPy arrays."""
    bonds = []
    name_ids = []
    for i in range(backbone_len):
        name_ids.append(0)  # _B
        if i > 0:
            bonds.append((i - 1, i))
    cursor = backbone_len
    for i in range(0, backbone_len, 2):
        prev = i
        for _ in range(side_len):
            name_ids.append(1)  # _A
            bonds.append((prev, cursor))
            prev = cursor
            cursor += 1
    n = len(name_ids)
    return {
        "positions": np.zeros((n, 3), dtype=np.float64),
        "names": ["_B", "_A"],
        "name_ids": np.asarray(name_ids, dtype=np.uint16),
        "elements": np.zeros(n, dtype=np.uint8),
        "masses": np.ones(n, dtype=np.float32),
        "charges": np.zeros(n, dtype=np.float32),
        "bonds": np.asarray(bonds, dtype=np.int32),
    }


def _build_linear_template(chain_len: int = 100) -> dict:
    """Build a linear CG chain template directly in NumPy arrays."""
    bonds = np.column_stack(
        [np.arange(chain_len - 1, dtype=np.int32), np.arange(1, chain_len, dtype=np.int32)]
    )
    name_ids = np.ones(chain_len, dtype=np.uint16)
    name_ids[0] = 0
    name_ids[-1] = 0
    return {
        "positions": np.zeros((chain_len, 3), dtype=np.float64),
        "names": ["_A", "_B"],
        "name_ids": name_ids,
        "elements": np.zeros(chain_len, dtype=np.uint8),
        "masses": np.ones(chain_len, dtype=np.float32),
        "charges": np.zeros(chain_len, dtype=np.float32),
        "bonds": bonds,
    }


def test_5m_bead_limit_and_1m_random_copolymer(monkeypatch):
    """Verify 5M-bead linear/comb/G8-dendrimer and 1M random-copolymer scaling."""
    monkeypatch.delenv("GMSO_SOA_PURE_PYTHON", raising=False)

    # 1) 5M linear CG (50,000 chains x 100 beads)
    t0 = time.perf_counter()
    lin_tmpl = _build_linear_template(100)
    top = gmso.Topology.from_replicated_arrays(
        lin_tmpl, 50_000, box=gmso.Box([200.0, 200.0, 200.0])
    )
    top.identify_connections()
    snap, _ = to_gsd_snapshot(top, shift_coords=False, parse_special_pairs=False)
    dt = time.perf_counter() - t0
    assert top.n_sites == 5_000_000
    assert snap.particles.N == 5_000_000
    assert snap.bonds.N == 50_000 * 99
    assert snap.angles.N == 50_000 * 98
    assert snap.dihedrals.N == 50_000 * 97
    assert snap.impropers.N == 0
    assert top.memory_report()["total_bytes_per_atom"] < 150.0
    assert dt < 30.0
    del snap, top
    gc.collect()

    # 2) 5M branched comb CG (28,571 combs x 175 beads = 4,999,925 beads)
    t0 = time.perf_counter()
    comb_tmpl = _build_comb_template(backbone_len=50, side_len=5)
    n_combs = 5_000_000 // len(comb_tmpl["name_ids"])
    top = gmso.Topology.from_replicated_arrays(
        comb_tmpl, n_combs, box=gmso.Box([200.0, 200.0, 200.0])
    )
    top.identify_connections()
    snap, _ = to_gsd_snapshot(top, shift_coords=False, parse_special_pairs=False)
    dt = time.perf_counter() - t0
    assert snap.particles.N == n_combs * len(comb_tmpl["name_ids"])
    assert snap.bonds.N == n_combs * len(comb_tmpl["bonds"])
    assert snap.impropers.N > 0
    assert sorted(snap.particles.types) == ["_A", "_B"]
    assert dt < 30.0
    del snap, top
    gc.collect()

    # 3) 5M G8 dendrimer CG (6,527 copies x 766 beads = 4,999,682 beads)
    t0 = time.perf_counter()
    dend_tmpl = _build_dendrimer_template(generations=8)
    n_dends = 5_000_000 // len(dend_tmpl["name_ids"])
    top = gmso.Topology.from_replicated_arrays(
        dend_tmpl, n_dends, box=gmso.Box([200.0, 200.0, 200.0])
    )
    top.identify_connections()
    snap, _ = to_gsd_snapshot(top, shift_coords=False, parse_special_pairs=False)
    dt = time.perf_counter() - t0
    assert snap.particles.N == n_dends * len(dend_tmpl["name_ids"])
    assert snap.bonds.N == n_dends * len(dend_tmpl["bonds"])
    assert snap.impropers.N > 0
    assert sorted(snap.particles.types) == ["_A", "_B", "_C"]
    assert dt < 30.0
    del snap, top
    gc.collect()

    # 4) 1M heterogeneous random-sequence copolymer (10,000 chains x 100 beads)
    t0 = time.perf_counter()
    rng = np.random.default_rng(123)
    n_chains, chain_len = 10_000, 100
    n_total = n_chains * chain_len
    name_ids = rng.integers(0, 3, size=n_total, dtype=np.uint16)
    base_bonds = np.column_stack(
        [np.arange(chain_len - 1, dtype=np.int32), np.arange(1, chain_len, dtype=np.int32)]
    )
    offsets = (np.arange(n_chains, dtype=np.int32) * chain_len)[:, None, None]
    bonds = (base_bonds[None, :, :] + offsets).reshape(-1, 2)
    top = gmso.Topology.from_arrays(
        positions=np.zeros((n_total, 3), dtype=np.float64),
        bond_members=bonds,
        name_ids=name_ids,
        name_table=["_A", "_B", "_C"],
        masses=np.ones(n_total, dtype=np.float32),
        charges=np.zeros(n_total, dtype=np.float32),
        box=gmso.Box([120.0, 120.0, 120.0]),
    )
    top.identify_connections()
    snap, _ = to_gsd_snapshot(top, shift_coords=False, parse_special_pairs=False)
    dt = time.perf_counter() - t0
    assert snap.particles.N == 1_000_000
    assert snap.bonds.N == n_chains * 99
    assert snap.angles.N == n_chains * 98
    assert snap.dihedrals.N == n_chains * 97
    assert sorted(snap.particles.types) == ["_A", "_B", "_C"]
    assert len(snap.bonds.types) == 6  # AA, AB, AC, BB, BC, CC
    assert dt < 20.0
    _ = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    del snap, top
    gc.collect()
