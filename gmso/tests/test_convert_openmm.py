import pytest
import unyt as u
from unyt.testing import assert_allclose_units

from gmso.core.box import Box
from gmso.external.convert_openmm import to_openmm
from gmso.tests.base_test import BaseTest
from gmso.utils.io import has_openmm, has_openmm_unit, import_

if has_openmm and has_openmm_unit:
    openmm_unit = import_("openmm.unit")


@pytest.mark.skipif(not has_openmm, reason="OpenMM is not installed")
@pytest.mark.skipif(not has_openmm_unit, reason="OpenMM units is not installed")
class TestOpenMM(BaseTest):
    def test_openmm_modeller(self, typed_ar_system):
        to_openmm(typed_ar_system, openmm_object="modeller")

    def test_openmm_topology(self, typed_ar_system):
        to_openmm(typed_ar_system, openmm_object="topology")

    def test_n_atoms(self, typed_ar_system):
        n_topology_sites = len(typed_ar_system.sites)
        modeller = to_openmm(typed_ar_system, openmm_object="modeller")
        n_modeller_atoms = len([i for i in modeller.topology.atoms()])

        assert n_topology_sites == n_modeller_atoms

    def test_box_dims(self, typed_ar_system):
        omm_top = to_openmm(typed_ar_system)
        topology_lengths = typed_ar_system.box.lengths
        omm_lengths = omm_top.getUnitCellDimensions()

        assert_allclose_units(
            topology_lengths.value, omm_lengths._value, rtol=1e-5, atol=1e-8
        )

    def test_particle_positions(self, typed_ar_system):
        typed_ar_system.sites[0].position = (1, 1, 1) * u.nanometer
        omm_top = to_openmm(typed_ar_system, openmm_object="modeller")

        assert_allclose_units(
            omm_top.positions._value,
            typed_ar_system.positions.value,
            rtol=1e-5,
            atol=1e-8,
        )

    def test_position_units(self, typed_ar_system):
        typed_ar_system.box = Box(lengths=[1, 1, 1])
        omm_top = to_openmm(typed_ar_system, openmm_object="modeller")
        assert isinstance(omm_top.positions.unit, type(openmm_unit.nanometer))

    def test_chains_residues_and_bonds(self):
        from gmso.core.atom import Atom
        from gmso.core.bond import Bond
        from gmso.core.element import element_by_symbol
        from gmso.core.topology import Topology

        top = Topology()
        a1 = Atom(
            name="N",
            position=[0.0, 0.0, 0.0] * u.nm,
            element=element_by_symbol("N"),
            residue=("ALA", 5, "A"),
        )
        a2 = Atom(
            name="CA",
            position=[0.15, 0.0, 0.0] * u.nm,
            element=element_by_symbol("C"),
            residue=("ALA", 5, "A"),
        )
        a3 = Atom(
            name="CA",
            position=[0.5, 0.0, 0.0] * u.nm,
            element=element_by_symbol("C"),
            residue=("GLY", 5, "A", "A"),
        )
        b1 = Atom(
            name="CA",
            position=[1.0, 0.0, 0.0] * u.nm,
            element=element_by_symbol("C"),
            residue=("ALA", 5, "B"),
        )
        for site in (a1, a2, a3, b1):
            top.add_site(site)
        top.add_connection(Bond(connection_members=(a1, a2), bond_order=1.0))

        omm_top = to_openmm(top)
        assert [c.id for c in omm_top.chains()] == ["A", "B"]
        assert [
            (r.name, r.id, r.chain.id, r.insertionCode) for r in omm_top.residues()
        ] == [
            ("ALA", "5", "A", ""),
            ("GLY", "5", "A", "A"),
            ("ALA", "5", "B", ""),
        ]
        bonds = list(omm_top.bonds())
        assert len(bonds) == 1
        assert bonds[0].order == 1
