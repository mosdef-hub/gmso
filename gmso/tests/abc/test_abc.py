import pytest

from gmso.abc.abstract_site import Molecule, Residue, Site
from gmso.tests.base_test import BaseTest


class TestSite(BaseTest):
    def test_molecule(self):
        molecule = Molecule()
        molecule.__repr__()
        assert molecule.number == 0
        assert molecule.isrigid is False

    def test_residue(self):
        residue = Residue()
        residue.__repr__()
        assert residue.number == 0
        assert residue.chain_id is None
        assert residue.insertion_code is None

    def test_residue_chain_and_insertion_code(self):
        from gmso.core.atom import Atom

        ala_a = Residue(name="ALA", number=5, chain_id="A")
        ala_b = Residue(name="ALA", number=5, chain_id="B")
        ala_ins = Residue(name="ALA", number=5, chain_id="A", insertion_code="A")

        assert ala_a != ala_b
        assert ala_a != ala_ins
        assert len({ala_a, ala_b, ala_ins}) == 3
        assert ala_a == ("ALA", 5)
        assert "chain_id='A'" in repr(ala_a)
        assert "insertion_code='A'" in repr(ala_ins)

        atom2 = Atom(name="CA", residue=("ALA", 5))
        assert atom2.residue == Residue(name="ALA", number=5)
        atom3 = Atom(name="CA", residue=("ALA", 5, "A"))
        assert atom3.residue == ala_a
        atom4 = Atom(name="CA", residue=("ALA", 5, "A", "A"))
        assert atom4.residue == ala_ins

        with pytest.raises(ValueError):
            Atom(name="CA", residue=("ALA",))

    def test_site(self):
        with pytest.raises(TypeError):
            Site()
