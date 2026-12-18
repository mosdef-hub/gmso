import logging

import numpy as np
import pytest
import unyt as u
from unyt.testing import assert_allclose_units

import gmso
from gmso.core.atom import Atom
from gmso.core.topology import Topology as Top
from gmso.exceptions import GMSOError
from gmso.external.convert_mbuild import from_mbuild, to_mbuild
from gmso.tests.base_test import BaseTest
from gmso.utils.io import has_mbuild

if has_mbuild:
    import mbuild as mb
    from mbuild.box import Box


@pytest.mark.skipif(not has_mbuild, reason="mBuild is not installed")
class TestConvertMBuild(BaseTest):
    @pytest.fixture
    def mb_ethane(self):
        return mb.lib.molecules.Ethane()

    def test_from_mbuild_ethane(self, mb_ethane):
        top = from_mbuild(mb_ethane)
        assert top.n_sites == 8
        assert top.n_connections == 7
        for i in range(top.n_sites):
            assert isinstance(top.sites[i].element, gmso.Element)
            assert top.sites[i].name == top.sites[i].element.symbol
            assert top.sites[i].residue.name == "CH3"
            assert top.sites[i].molecule.name == "Ethane"

        unlabeled_top = from_mbuild(mb_ethane, parse_label=False)
        assert unlabeled_top.n_sites == 8
        assert unlabeled_top.n_connections == 7
        for site in unlabeled_top.sites:
            assert site.name == site.element.symbol
            assert site.residue is None
            assert site.molecule is None

    def test_from_mbuild_argon(self, ar_system):
        # ar_system is a 3x3x3nm box filled with 100 argon sites using
        # mBuild, and then converted to topology via from_mbuild.

        top = ar_system

        assert top.n_sites == 100
        assert top.n_connections == 0
        for i in range(top.n_sites):
            assert isinstance(top.sites[i].element, gmso.Element)
            assert top.sites[i].name == top.sites[i].element.symbol

        for site in top.sites:
            assert site.molecule.name == "Ar"

    def test_from_mbuild_single_particle(self):
        compound = mb.Compound()
        top = from_mbuild(compound, parse_label=False)

        assert top.n_sites == 1
        assert top.n_connections == 0
        assert top.sites[0].residue == top.sites[0].molecule is None

    def test_to_mbuild_name_none(self):
        top = Top()
        top.add_site(Atom(position=[0.0, 0.0, 0.0]))
        top.name = None
        compound = to_mbuild(top)

        assert compound.name == "Compound"

    def test_full_conversion(self, ethane):
        top = ethane

        new = to_mbuild(top)

        assert new.n_particles == 8
        assert new.n_bonds == 7
        for i in range(new.n_particles):
            assert np.isclose(new[i].xyz, top.sites[i].position.value).all()

    @pytest.mark.skipif(
        has_mbuild and not hasattr(mb.Compound(), "formal_charge"),
        reason="This version of mBuild has no formal_charge",
    )
    def test_round_trip_formal_charge(self):
        acetate = mb.Compound(name="ACT")
        oxygens = [
            mb.Particle(name="O", element="O", pos=[0.1, y, 0], formal_charge=charge)
            for y, charge in ((0.1, 0), (-0.1, -1))
        ]
        acetate.add([mb.Particle(name="C", element="C"), *oxygens])

        top = from_mbuild(acetate)
        assert [site.formal_charge for site in top.sites] == [None, 0, -1]
        compound = to_mbuild(top)
        assert [p.formal_charge for p in compound.particles()] == [None, 0, -1]

    @pytest.mark.skipif(
        has_mbuild and not hasattr(mb.Compound(), "residue_number"),
        reason="This version of mBuild has no residue_number or chain_id",
    )
    def test_round_trip_residue_identity(self):
        def make_residue(name, number, x_offset, insertion_code=None):
            res = mb.Compound(name=name)
            res.residue_number = number
            if insertion_code is not None:
                res.insertion_code = insertion_code
            n_atom = mb.Particle(name="N", element="N", pos=[x_offset, 0.0, 0.0])
            ca_atom = mb.Particle(
                name="CA", element="C", pos=[x_offset + 0.15, 0.0, 0.0]
            )
            res.add([n_atom, ca_atom])
            res.add_bond((n_atom, ca_atom), bond_order=1.0)
            return res

        chain_a = mb.Compound(name="A")
        chain_a.chain_id = "A"
        chain_a.add(
            [
                make_residue("ALA", 5, 0.0),
                make_residue("GLY", 5, 0.5, insertion_code="A"),
            ]
        )
        chain_b = mb.Compound(name="B")
        chain_b.chain_id = "B"
        chain_b.add(make_residue("ALA", 5, 1.0))

        system = mb.Compound(name="dimer")
        system.add([chain_a, chain_b])

        top = from_mbuild(system)
        unique_residues = list(top.unique_site_labels("residue"))
        assert len(unique_residues) == 3
        assert [
            (r.name, r.number, r.chain_id, r.insertion_code) for r in unique_residues
        ] == [
            ("ALA", 5, "A", None),
            ("GLY", 5, "A", "A"),
            ("ALA", 5, "B", None),
        ]

        rebuilt = to_mbuild(top)
        assert [(c.name, c.chain_id) for c in rebuilt.children] == [
            ("A", "A"),
            ("B", "B"),
        ]
        rebuilt_residues = [
            (r.name, r.residue_number, chain.chain_id, r.insertion_code)
            for chain in rebuilt.children
            for r in chain.children
        ]
        assert rebuilt_residues == [
            ("ALA", 5, "A", None),
            ("GLY", 5, "A", "A"),
            ("ALA", 5, "B", None),
        ]

    def test_round_trip_bond_order(self):
        formaldehyde = mb.Compound(name="FOR")
        carbon = mb.Particle(name="C", element="C")
        oxygen = mb.Particle(name="O", element="O", pos=[0.12, 0, 0])
        hydrogens = [
            mb.Particle(name="H", element="H", pos=[-0.05, y, 0]) for y in (0.1, -0.1)
        ]
        formaldehyde.add([carbon, oxygen, *hydrogens])
        formaldehyde.add_bond((carbon, oxygen), bond_order=2.0)
        for hydrogen in hydrogens:
            formaldehyde.add_bond((carbon, hydrogen), bond_order=1.0)

        compound = to_mbuild(from_mbuild(formaldehyde))
        orders = {
            frozenset((a.name, b.name)): data["bond_order"]
            for a, b, data in compound.bonds(return_bond_order=True)
        }
        assert orders == {frozenset("CO"): 2.0, frozenset("CH"): 1.0}
        assert compound.n_bonds == 3

    def test_3_layer_compound(self):
        top_cmpnd = mb.Compound(name="top")
        mid_cmpnd = mb.Compound(name="mid")
        bot_cmpnd = mb.Compound(name="bot")

        top_cmpnd.add(mid_cmpnd)
        mid_cmpnd.add(bot_cmpnd)

        top_cmpnd.periodicity = [True, True, True]

        top = from_mbuild(top_cmpnd, parse_label=True)

        assert top.n_sites == 1
        assert top.sites[0].molecule == ("bot", 0)
        assert top.sites[0].residue == ("bot", 0)

    def test_4_layer_compound(self):
        l0_cmpnd = mb.Compound(name="l0")
        l1_cmpnd = mb.Compound(name="l1")
        l2_cmpnd = mb.Compound(name="l2")
        particle = mb.Compound(name="particle")

        l0_cmpnd.add(l1_cmpnd)
        l1_cmpnd.add(l2_cmpnd)
        l2_cmpnd.add(particle)

        l0_cmpnd.periodicity = [True, True, True]

        top = from_mbuild(l0_cmpnd, parse_label=True)

        assert top.n_sites == 1
        assert top.sites[0].molecule == ("particle", 0)

    def test_uneven_hierarchy(self):
        top_cmpnd = mb.Compound(name="top")
        mid_cmpnd = mb.Compound(name="mid")
        particle1 = mb.Compound(name="particle1")
        particle2 = mb.Compound(name="particle2")

        top_cmpnd.add(mid_cmpnd)
        top_cmpnd.add(particle1)
        mid_cmpnd.add(particle2)

        top_cmpnd.periodicity = [True, True, True]

        top = from_mbuild(top_cmpnd, parse_label=True)

        assert top.n_sites == 2
        for site in top.sites:
            if site.name == "particle2":
                assert site.group == "mid"
                assert site.molecule == ("particle2", 0)
            elif site.name == "particle1":
                assert site.molecule == ("particle1", 0)

    def test_pass_box(self, mb_ethane):
        mb_box = Box(lengths=[3, 3, 3])

        top = from_mbuild(mb_ethane, box=mb_box, parse_label=True)
        assert_allclose_units(top.box.lengths, [3, 3, 3] * u.nm, rtol=1e-5, atol=1e-8)

    def test_pass_failed_box(self, mb_ethane):
        with pytest.raises(TypeError):
            from_mbuild(mb_ethane, box=[3, 3, 3], parse_label=True)

    def test_pass_box_bounding(self, mb_ethane):
        mb_ethane.periodicity = [False, False, False]
        top = from_mbuild(mb_ethane, parse_label=True)
        assert_allclose_units(
            top.box.lengths,
            (mb_ethane.get_boundingbox().lengths) * u.nm,
            rtol=1e-5,
            atol=1e-8,
        )

    def test_empty_compound_name(self):
        compound = mb.load("CCOC", smiles=True)
        top = from_mbuild(compound)
        assert top.name is not None

    def test_hierarchical_structure(self, hierarchical_top):
        for label in ("polymer", "water", "cyclopentane"):
            assert label in hierarchical_top.unique_site_labels(
                "molecule", name_only=True
            )
        for label in ("sol1", "sol2"):
            assert label in hierarchical_top.unique_site_labels("group", name_only=True)

    @pytest.mark.skipif(not has_mbuild, reason="mBuild is not installed")
    def test_group_2_level_compound(self):
        mb_cpd = mb.Compound(name="_CH4", mass=12)
        filled_box = mb.fill_box(mb_cpd, n_compounds=2, density=0.01)
        filled_box.name = "group1"
        top = from_mbuild(filled_box)
        for site in top.sites:
            assert site.group == filled_box.name

    @pytest.mark.skipif(not has_mbuild, reason="mBuild is not installed")
    def test_custom_groups_from_compound(self):
        mb_cpd1 = mb.Compound(name="_CH4")

        first_bead = mb.Compound(name="_CH3")
        middle_bead = mb.Compound(name="_CH2")
        last_bead = mb.Compound(name="_CH3")
        mb_cpd2 = mb.Compound(name="Alkane")
        [mb_cpd2.add(cpd) for cpd in [first_bead, middle_bead, last_bead]]
        mb_cpd2.add_bond((first_bead, middle_bead))
        mb_cpd2.add_bond((last_bead, middle_bead))

        mb_cpd3 = mb.load("O", smiles=True)
        mb_cpd3.name = "O"

        filled_box1 = mb.fill_box([mb_cpd1, mb_cpd2], n_compounds=[2, 2], box=[5, 5, 5])
        filled_box1.name = "box1"
        filled_box2 = mb.fill_box(mb_cpd3, n_compounds=2, box=[5, 5, 5])
        filled_box2.name = "box2"

        top_box = mb.Compound()
        top_box.add(filled_box1)
        top_box.add(filled_box2)
        top_box.name = "top"

        list_of_groups = [
            (["top"], [14]),  # top level of hierarchy
            (["box1", "box2"], [8, 6]),  # middle level of hierarchy
            (["_CH4", "_CH2", "_CH3", "O"], [2, 2, 4, 6]),  # particle level
            (
                ["box2", "Alkane", "_CH4"],
                [6, 6, 2],
            ),  # multiple different levels
        ]
        for groups, n_groups in list_of_groups:
            top = from_mbuild(top_box, custom_groups=groups)
            assert np.all([site.group in groups for site in top.sites])
            for n, gname in zip(n_groups, groups):
                assert len([True for site in top.sites if site.group == gname]) == n

    @pytest.mark.skipif(not has_mbuild, reason="mBuild is not installed")
    def test_single_custom_group(self):
        mb_cpd1 = mb.Compound(name="_CH4")
        mb_cpd2 = mb.Compound(name="_CH3")
        filled_box = mb.fill_box(
            [mb_cpd1, mb_cpd2], n_compounds=[2, 2], box=[5, 5, 5], seed=20
        )
        filled_box.name = "box1"

        top = from_mbuild(filled_box, custom_groups=filled_box.name)
        assert (
            len([True for site in top.sites if site.group == filled_box.name])
            == filled_box.n_particles
        )

    @pytest.mark.skipif(not has_mbuild, reason="mBuild is not installed")
    def test_bad_custom_groups_from_compound(self, caplog):
        mb_cpd1 = mb.Compound(name="_CH4")
        mb_cpd2 = mb.Compound(name="_CH3")
        filled_box = mb.fill_box(
            [mb_cpd1, mb_cpd2], n_compounds=[2, 2], box=[5, 5, 5], seed=13
        )
        match = (
            "Not all custom groups (['_CH4', '_CH3', '_CH5'], is are being used when"
        )
        with caplog.at_level(logging.INFO, logger="gmso"):
            from_mbuild(filled_box, custom_groups=["_CH4", "_CH3", "_CH5"])
        assert match in caplog.text

        with pytest.raises(GMSOError):
            from_mbuild(filled_box, custom_groups=["_CH4"])

        with pytest.raises(TypeError):
            from_mbuild(filled_box, custom_groups=mb_cpd1)

        with pytest.raises(TypeError):
            from_mbuild(filled_box, custom_groups=[mb_cpd1])

    @pytest.mark.skipif(not has_mbuild, reason="mBuild is not installed")
    def test_nontop_level_compound(self, mb_ethane):
        cpd = mb.Compound(name="top")
        cpd.add(mb_ethane)
        with pytest.raises(AssertionError):
            from_mbuild(mb_ethane)

    @pytest.mark.skipif(not has_mbuild, reason="mBuild is not installed")
    def test_shared_molecule_and_residue_identity(self, mb_ethane):
        from gmso.core.atom import Atom
        from gmso.utils.sorting import reindex_molecules

        eth1 = mb.clone(mb_ethane)
        eth2 = mb.clone(mb_ethane)
        ar = mb.Compound(name="Ar")
        box = mb.Compound(name="Box")
        box.add([eth1, eth2, ar])

        top = from_mbuild(box)

        eth0_sites = [
            s
            for s in top.sites
            if s.molecule.name == "Ethane" and s.molecule.number == 0
        ]
        eth1_sites = [
            s
            for s in top.sites
            if s.molecule.name == "Ethane" and s.molecule.number == 1
        ]
        ar_sites = [s for s in top.sites if s.molecule.name == "Ar"]

        assert len(eth0_sites) == 8
        assert len(eth1_sites) == 8
        assert len(ar_sites) == 1

        # Sites in the same molecule share one Molecule instance.
        assert all(s.molecule is eth0_sites[0].molecule for s in eth0_sites)
        assert all(s.molecule is eth1_sites[0].molecule for s in eth1_sites)
        assert eth0_sites[0].molecule is not eth1_sites[0].molecule

        # Sites in the same residue share one Residue instance.
        by_res = {}
        for s in top.sites:
            by_res.setdefault((s.residue.name, s.residue.number), []).append(s)
        assert len(by_res) == 5
        for sites in by_res.values():
            assert all(s.residue is sites[0].residue for s in sites)
        unique_res_ids = {id(s.residue) for s in top.sites}
        assert len(unique_res_ids) == 5

        # Unbonded particle uses itself as its residue.
        assert ar_sites[0].residue.name == "Ar"
        assert ar_sites[0].residue.number == 0

        # model_construct Atom matches standard Atom model_dump.
        sample = eth0_sites[0]
        rebuilt = Atom(
            name=sample.name,
            position=sample.position,
            element=sample.element,
            charge=sample.charge,
            formal_charge=sample.formal_charge,
            mass=sample.mass,
            molecule=sample.molecule,
            residue=sample.residue,
            group=sample.group,
        )
        assert sample.model_dump() == rebuilt.model_dump()

        # Reindexing shared Molecule instances shifts each molecule once.
        eth0_sites[0].molecule.number = 2
        eth1_sites[0].molecule.number = 3
        reindex_molecules(top)
        assert all(s.molecule.number == 0 for s in eth0_sites)
        assert all(s.molecule.number == 1 for s in eth1_sites)
