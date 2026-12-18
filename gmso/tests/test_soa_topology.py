"""Parity and scaling tests for gmso.SoATopology across arbitrary topologies."""

import os

import mbuild as mb
import numpy as np
import pytest
import unyt as u

import gmso
from gmso.core.soa_topology import SoATopology
from gmso.external.convert_hoomd import to_gsd_snapshot
from gmso.external.convert_mbuild import from_mbuild


def _make_cg_dendrimer(generations: int = 2) -> mb.Compound:
    """Build a degree-3 coarse-grained dendrimer mBuild Compound."""
    comp = mb.Compound(name="cg_dendrimer")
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


def _make_cyclopentane() -> mb.Compound:
    """Build a 5-membered ring compound with bonds."""
    comp = mb.Compound(name="ring5")
    beads = []
    for i in range(5):
        angle = 2.0 * np.pi * i / 5.0
        b = mb.Compound(
            name="C",
            pos=[0.15 * np.cos(angle), 0.15 * np.sin(angle), 0.0],
            element="C",
        )
        comp.add(b)
        beads.append(b)
    for i in range(5):
        comp.add_bond((beads[i], beads[(i + 1) % 5]))
    comp.box = mb.Box([5.0, 5.0, 5.0])
    return comp


def _assert_snapshot_parity(ref_snap, soa_snap):
    assert soa_snap.particles.N == ref_snap.particles.N
    assert list(soa_snap.particles.types) == list(ref_snap.particles.types)
    assert np.array_equal(soa_snap.particles.typeid, ref_snap.particles.typeid)
    assert np.allclose(soa_snap.particles.position, ref_snap.particles.position, atol=1e-6)
    assert np.allclose(soa_snap.particles.mass, ref_snap.particles.mass, atol=1e-6)
    assert np.allclose(soa_snap.particles.charge, ref_snap.particles.charge, atol=1e-6)

    for attr in ("bonds", "angles", "dihedrals", "impropers"):
        ref_grp = getattr(ref_snap, attr)
        soa_grp = getattr(soa_snap, attr)
        assert soa_grp.N == ref_grp.N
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
        assert soa_pairs == ref_pairs


@pytest.mark.parametrize("pure_python", [False, True])
@pytest.mark.parametrize(
    "builder",
    [_make_cg_dendrimer, _make_branched_comb, _make_cyclopentane],
    ids=["cg_dendrimer", "cg_comb", "ring5"],
)
def test_soa_parity_arbitrary_topologies(monkeypatch, pure_python, builder):
    """SoATopology matches gmso.Topology on dendrimers, combs, and rings."""
    if pure_python:
        monkeypatch.setenv("GMSO_SOA_PURE_PYTHON", "1")
    else:
        monkeypatch.delenv("GMSO_SOA_PURE_PYTHON", raising=False)

    comp = builder()
    ref_top = from_mbuild(comp)
    for site in ref_top.sites:
        if site.mass is None:
            site.mass = 1.0 * u.amu
    ref_top.identify_connections()

    soa_top = SoATopology.from_mbuild(comp)
    soa_top.masses = np.where(np.isnan(soa_top.masses), 1.0, soa_top.masses).astype(
        np.float32
    )
    soa_top.identify_connections()

    assert soa_top.n_sites == ref_top.n_sites
    assert soa_top.n_bonds == ref_top.n_bonds
    assert soa_top.n_angles == ref_top.n_angles
    assert soa_top.n_dihedrals == ref_top.n_dihedrals
    assert soa_top.n_impropers == ref_top.n_impropers

    ref_snap, _ = to_gsd_snapshot(ref_top, parse_special_pairs=False)
    soa_snap, _ = to_gsd_snapshot(soa_top, parse_special_pairs=False)
    _assert_snapshot_parity(ref_snap, soa_snap)


def test_from_replicated_arrays_mixed_topologies():
    """from_replicated_arrays stamps mixed dendrimer + comb templates cleanly."""
    dend = _make_cg_dendrimer(generations=2)
    comb = _make_branched_comb()

    def _extract(comp):
        particles = list(comp.particles())
        idx = {p: i for i, p in enumerate(particles)}
        names = []
        name_to_id = {}
        nids = np.empty(len(particles), dtype=np.int32)
        for i, p in enumerate(particles):
            if p.name not in name_to_id:
                name_to_id[p.name] = len(names)
                names.append(p.name)
            nids[i] = name_to_id[p.name]
        bonds = np.array([(idx[a], idx[b]) for a, b in comp.bonds()], dtype=np.int32)
        return {
            "positions": comp.xyz.copy(),
            "names": names,
            "name_ids": nids,
            "elements": np.zeros(len(particles), dtype=np.uint8),
            "masses": np.ones(len(particles), dtype=np.float32),
            "charges": np.zeros(len(particles), dtype=np.float32),
            "bonds": bonds,
        }

    t_dend = _extract(dend)
    t_comb = _extract(comb)
    soa = SoATopology.from_replicated_arrays(
        [t_dend, t_comb],
        [4, 3],
        box=gmso.Box([20.0, 20.0, 20.0]),
    )
    assert soa.n_sites == 4 * dend.n_particles + 3 * comb.n_particles
    assert soa.n_bonds == 4 * dend.n_bonds + 3 * comb.n_bonds

    snap, _ = to_gsd_snapshot(soa, parse_special_pairs=False)
    assert snap.particles.N == soa.n_sites
    assert snap.bonds.N == soa.n_bonds
    assert sorted(snap.particles.types) == ["_A", "_B", "_C"]


def test_site_proxy_mutation():
    """Mutating a SiteProxy writes directly into the backing SoA arrays."""
    soa = SoATopology.from_arrays(
        positions=np.zeros((3, 3), dtype=np.float64),
        bond_members=np.array([[0, 1], [1, 2]], dtype=np.int32),
        names=["_A", "_A", "_A"],
        masses=np.ones(3, dtype=np.float32),
        charges=np.zeros(3, dtype=np.float32),
        box=gmso.Box([5.0, 5.0, 5.0]),
    )
    site1 = soa.sites[1]
    site1.position = np.array([1.0, 2.0, 3.0]) * u.nm
    site1.charge = 0.5 * u.elementary_charge
    assert np.allclose(soa.positions[1], [1.0, 2.0, 3.0])
    assert np.isclose(soa.charges[1], 0.5)
