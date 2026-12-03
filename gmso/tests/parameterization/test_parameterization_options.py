import itertools
import random
from copy import deepcopy

import forcefield_utilities as ffutils
import mbuild as mb
import pytest
from foyer.exceptions import FoyerError

import gmso
from gmso.core.forcefield import ForceField
from gmso.core.topology import Topology
from gmso.external.convert_mbuild import from_mbuild
from gmso.parameterization.parameterize import apply
from gmso.parameterization.topology_parameterizer import ParameterizationError
from gmso.tests.parameterization.parameterization_base_test import (
    ParameterizationBaseTest,
)
from gmso.tests.utils import get_path


class TestParameterizationOptions(ParameterizationBaseTest):
    def test_parameterization_different_combining_rule(self, ethane_methane_top):
        ff1 = ForceField()
        ff1.name = "FF1"
        ff1.scaling_factors = {
            "electrostatic14Scale": 1.0,
            "columbic14Scale": 1.0,
        }
        ff1.combining_rule = "lorrentz"
        ff2 = ForceField()
        ff2.name = "FF2"
        ff2.scaling_factors = {
            "electrostatic14Scale": 1.0,
            "columbic14Scale": 1.0,
        }

        ff2.combining_rule = "geometric"

        with pytest.raises(ParameterizationError):
            apply(ethane_methane_top, {"Ethane": ff1, "Methane": ff2})

    def test_populating_member_types(self, ethane):
        ethane.identify_connections()
        opls = ffutils.FoyerFFs().load(ffname="oplsaa").to_gmso_ff()
        apply(top=ethane, forcefields=opls, remove_untyped=True)
        for connection in ethane.connections:
            connection_type = connection.connection_type
            assert connection_type.member_types and connection_type.member_classes
            for i in range(len(connection_type.member_classes)):
                assert (
                    opls.atom_types[connection_type.member_types[i]].atomclass
                    == connection_type.member_classes[i]
                )

    def test_different_ffs_apply(self, ethane_methane_top):
        opls = ffutils.FoyerFFs().load(ffname="oplsaa").to_gmso_ff()
        opls_copy = ffutils.FoyerFFs().load(ffname="oplsaa").to_gmso_ff()
        opls_copy.scaling_factors = {
            "nonBonded14Scale": 1.2,
            "electrostatics14Scale": 1.5,
        }
        ethane_methane_top.identify_connections()
        apply(
            ethane_methane_top,
            {"Ethane": opls, "Methane": opls_copy},
            "molecule",
        )

        assert ethane_methane_top.combining_rule == "geometric"
        assert (
            ethane_methane_top.get_lj_scale(molecule_id="Ethane", interaction="14")
            == opls.scaling_factors["nonBonded14Scale"]
            == 0.5
        )
        assert (
            ethane_methane_top.get_electrostatics_scale(
                molecule_id="Ethane", interaction="14"
            )
            == opls.scaling_factors["electrostatics14Scale"]
            == 0.5
        )

        assert (
            ethane_methane_top.get_lj_scale(molecule_id="Methane", interaction="14")
            == opls_copy.scaling_factors["nonBonded14Scale"]
            == 1.2
        )
        assert (
            ethane_methane_top.get_electrostatics_scale(
                molecule_id="Methane", interaction="14"
            )
            == opls_copy.scaling_factors["electrostatics14Scale"]
            == 1.5
        )

    """ Change to molecule"""

    def test_no_molecule_dict_ff(self, oplsaa_gmso):
        top = Topology(name="topWithNoMolecule")
        with pytest.raises(ParameterizationError):
            apply(top, {"moleculeA": oplsaa_gmso})
        assert not top.is_typed()

    def test_missing_group_name_ff(self, oplsaa_gmso, caplog):
        top = Topology(name="top1")
        for j in range(0, 10, 2):
            top.add_site(gmso.Atom(name=f"Atom_{j + 1}", group="groupB"))
        apply(top, {"groupA": oplsaa_gmso}, match_ff_by="group")
        match = (
            r"Group/molecule groupB will not be parameterized, as the forcefield "
            r"to parameterize it is missing."
        )
        assert match in caplog.text

    def test_diff_combining_rules_error(self, ethane_methane_top):
        ff1 = ForceField()
        ff1.combining_rule = "lorentz"
        ff2 = ForceField()
        ff2.combining_rule = "geometric"
        with pytest.raises(ParameterizationError, match=""):
            apply(ethane_methane_top, {"Ethane": ff1, "Methane": ff2})

    def test_empty_ff_foyer_error(self, ethane_methane_top):
        with pytest.raises(FoyerError):
            apply(ethane_methane_top, ForceField())

    def test_empty_top_parameterization(self, oplsaa_gmso):
        with pytest.raises(FoyerError):
            apply(top=Topology(), forcefields=oplsaa_gmso)

    @pytest.mark.parametrize(
        "speedup_by_molgraph, speedup_by_moltag",
        [(False, False), (True, False), (False, True), (True, True)],
    )
    def test_speedup_options(
        self,
        ethane_box_with_methane,
        oplsaa_gmso,
        speedup_by_molgraph,
        speedup_by_moltag,
    ):
        ethane_box_with_methane.identify_connections()
        apply(
            ethane_box_with_methane,
            oplsaa_gmso,
            identify_connections=False,
            speedup_by_molgraph=speedup_by_molgraph,
            speedup_by_moltag=speedup_by_moltag,
        )

        molecule_labels = ethane_box_with_methane.unique_site_labels("molecule")
        ethane_molecules = [
            label for label in molecule_labels if label.name == "Ethane"
        ]
        methane_molecules = [
            label for label in molecule_labels if label.name == "Methane"
        ]

        ethane_a = tuple(
            ethane_box_with_methane.iter_sites(
                "molecule", random.choice(ethane_molecules)
            )
        )
        ethane_b = tuple(
            ethane_box_with_methane.iter_sites(
                "molecule", random.choice(ethane_molecules)
            )
        )
        for atom_a, atom_b in zip(ethane_a, ethane_b):
            assert atom_a.atom_type == atom_b.atom_type
            assert atom_a.atom_type is not None

        methane_a = tuple(
            ethane_box_with_methane.iter_sites(
                "molecule", random.choice(methane_molecules)
            )
        )
        methane_b = tuple(
            ethane_box_with_methane.iter_sites(
                "molecule", random.choice(methane_molecules)
            )
        )
        for atom_a, atom_b in zip(methane_a, methane_b):
            assert atom_a.atom_type == atom_b.atom_type
            assert atom_a.atom_type is not None

    def test_remove_untyped(self, oplsaa_gmso):
        isopropane = mb.load("C(C)C", smiles=True)
        top1 = from_mbuild(isopropane)
        top1.identify_connections()
        assert top1.n_impropers != 0
        apply(top1, oplsaa_gmso, remove_untyped=False)
        assert top1.n_impropers != 0

        top2 = from_mbuild(isopropane)
        top2.identify_connections()
        assert top2.n_impropers != 0
        apply(top2, oplsaa_gmso, remove_untyped=True)
        assert top2.n_impropers == 0

    def test_match_ff_by_molecule(self, ethane_box_with_methane, oplsaa_gmso):
        ethane_box_with_methane.identify_connections()
        ff_dict = {"Ethane": oplsaa_gmso, "Methane": oplsaa_gmso}
        apply(
            ethane_box_with_methane,
            ff_dict,
            match_ff_by="molecule",
            identify_connections=False,
            speedup_by_molgraph=True,
            speedup_by_moltag=True,
        )
        assert ethane_box_with_methane.atom_types is not None

    def test_match_ff_by_group(self, ethane_box_with_methane, oplsaa_gmso):
        ethane_box_with_methane.identify_connections()
        for site in ethane_box_with_methane.sites:
            site.group = "Alkane"
        ff_dict = {
            "Alkane": oplsaa_gmso,
        }
        apply(
            ethane_box_with_methane,
            ff_dict,
            match_ff_by="group",
            identify_connections=False,
            speedup_by_molgraph=True,
            speedup_by_moltag=True,
        )
        assert ethane_box_with_methane.atom_types is not None

    @pytest.mark.parametrize(
        "speedup_by_molgraph, speedup_by_moltag, match_ff_by",
        [
            (False, False, "group"),
            (True, False, "group"),
            (False, True, "group"),
            (True, True, "group"),
            (False, False, "molecule"),
            (True, False, "molecule"),
            (False, True, "molecule"),
            (True, True, "molecule"),
        ],
    )
    def test_hierarchical_mol_structure(
        self,
        oplsaa_gmso,
        hierarchical_top,
        speedup_by_molgraph,
        speedup_by_moltag,
        match_ff_by,
    ):
        top = deepcopy(hierarchical_top)
        # Load forcefield dicts
        spce = ForceField(get_path("spce.xml"))
        if match_ff_by == "molecule":
            ff_dict = {
                "polymer": oplsaa_gmso,
                "cyclopentane": oplsaa_gmso,
                "water": spce,
            }
        elif match_ff_by == "group":
            ff_dict = {"sol1": oplsaa_gmso, "sol2": spce}
        else:
            raise ValueError("Unexpected value provided match_ff_by.")

        apply(
            top,
            ff_dict,
            speedup_by_molgraph=speedup_by_molgraph,
            speedup_by_moltag=speedup_by_moltag,
            match_ff_by=match_ff_by,
        )

    def test_bond_order(self):
        from gmso.core.views import PotentialFilters

        cpd = mb.load("C=CCC#CC(=O)O", smiles=True)
        top = from_mbuild(cpd)
        ff = ForceField(get_path("bond-order.xml"))
        ptop = apply(top, ff, identify_connections=True)
        assert len(ptop.atom_types) == 14
        assert len(ptop.bond_types) == 13
        # assert len(ptop.bond_types(PotentialFilters.UNIQUE_NAME_CLASS)) == 5
        assert len(ptop.bond_types(PotentialFilters.NAME)) == 5
        assert len(ptop.angle_types) == 18
        # assert len(ptop.angle_types(PotentialFilters.UNIQUE_NAME_CLASS)) == 5
        assert len(ptop.angle_types(PotentialFilters.NAME)) == 5
        assert len(ptop.dihedral_types) == 18
        # assert len(ptop.dihedral_types(PotentialFilters.UNIQUE_NAME_CLASS)) == 3
        assert len(ptop.dihedral_types(PotentialFilters.NAME)) == 3
        assert len(ptop.improper_types) == 7
        # assert len(ptop.improper_types(PotentialFilters.UNIQUE_NAME_CLASS)) == 3
        assert len(ptop.improper_types(PotentialFilters.NAME)) == 3

    def test_shared_atomclass_type_keyed_connections(self, tmp_path):
        """Types sharing an atomclass must still get their own type-keyed parameters.

        Regression: the connection lookup cache was keyed by atomclass alone, so
        the CH2-CH2 bond reused the first-matched CH3-CH2 parameters.
        """
        xml = """<?xml version='1.0' encoding='UTF-8'?>
<ForceField name="shared-class-test" version="0.0.1">
  <FFMetaData electrostatics14Scale="0" nonBonded14Scale="0.0" combiningRule="lorentz">
    <Units energy="kJ/mol" mass="amu" charge="elementary_charge" distance="nm"/>
  </FFMetaData>
  <AtomTypes expression="4 * epsilon * ((sigma/r)**12 - (sigma/r)**6)">
    <ParametersUnitDef parameter="epsilon" unit="kJ/mol"/>
    <ParametersUnitDef parameter="sigma" unit="nm"/>
    <AtomType name="CH3" atomclass="CX" element="_CH3" charge="0.0" mass="15.035" definition="_CH3">
      <Parameters><Parameter name="epsilon" value="0.8"/><Parameter name="sigma" value="0.375"/></Parameters>
    </AtomType>
    <AtomType name="CH2" atomclass="CX" element="_CH2" charge="0.0" mass="14.027" definition="_CH2">
      <Parameters><Parameter name="epsilon" value="0.4"/><Parameter name="sigma" value="0.395"/></Parameters>
    </AtomType>
  </AtomTypes>
  <BondTypes expression="k * (r-r_eq)**2">
    <ParametersUnitDef parameter="k" unit="kJ/mol/nm**2"/>
    <ParametersUnitDef parameter="r_eq" unit="nm"/>
    <BondType name="B_end" type1="CH3" type2="CH2">
      <Parameters><Parameter name="k" value="1000.0"/><Parameter name="r_eq" value="0.15"/></Parameters>
    </BondType>
    <BondType name="B_mid" type1="CH2" type2="CH2">
      <Parameters><Parameter name="k" value="2000.0"/><Parameter name="r_eq" value="0.16"/></Parameters>
    </BondType>
  </BondTypes>
  <AngleTypes expression="k * (theta - theta_eq)**2">
    <ParametersUnitDef parameter="k" unit="kJ/mol/rad**2"/>
    <ParametersUnitDef parameter="theta_eq" unit="radian"/>
    <AngleType name="A_end" type1="CH3" type2="CH2" type3="CH2">
      <Parameters><Parameter name="k" value="500.0"/><Parameter name="theta_eq" value="2.0"/></Parameters>
    </AngleType>
    <AngleType name="A_mid" type1="CH2" type2="CH2" type3="CH2">
      <Parameters><Parameter name="k" value="600.0"/><Parameter name="theta_eq" value="1.9"/></Parameters>
    </AngleType>
  </AngleTypes>
  <DihedralTypes expression="k * (1 + cos(n * phi - phi_eq))">
    <ParametersUnitDef parameter="k" unit="kJ/mol"/>
    <ParametersUnitDef parameter="n" unit="dimensionless"/>
    <ParametersUnitDef parameter="phi_eq" unit="radian"/>
    <DihedralType name="D_end" type1="CH3" type2="CH2" type3="CH2" type4="CH2">
      <Parameters><Parameter name="k" value="1.0"/><Parameter name="n" value="3"/><Parameter name="phi_eq" value="0.0"/></Parameters>
    </DihedralType>
    <DihedralType name="D_mid" type1="CH2" type2="CH2" type3="CH2" type4="CH2">
      <Parameters><Parameter name="k" value="2.0"/><Parameter name="n" value="3"/><Parameter name="phi_eq" value="0.0"/></Parameters>
    </DihedralType>
  </DihedralTypes>
</ForceField>
"""
        ff_path = tmp_path / "shared_class.xml"
        ff_path.write_text(xml)
        ff = ForceField(str(ff_path))

        # CH3-CH2-CH2-CH2-CH2-CH3 (united atom hexane)
        names = ["_CH3", "_CH2", "_CH2", "_CH2", "_CH2", "_CH3"]
        cpd = mb.Compound(name="HEX")
        particles = []
        for i, name in enumerate(names):
            p = mb.Compound(name=name, pos=[0.15 * i, 0.0, 0.0])
            cpd.add(p)
            particles.append(p)
        for a, b in itertools.pairwise(particles):
            cpd.add_bond((a, b))
        top = from_mbuild(cpd)
        top.identify_connections()
        apply(top, ff, identify_connections=False)

        def expected(member_names, end_name, mid_name):
            return end_name if "CH3" in member_names else mid_name

        for conn, end, mid in (
            [(b, "B_end", "B_mid") for b in top.bonds]
            + [(a, "A_end", "A_mid") for a in top.angles]
            + [(d, "D_end", "D_mid") for d in top.dihedrals]
        ):
            member_names = [s.atom_type.name for s in conn.connection_members]
            assert conn.connection_type.name == expected(member_names, end, mid), (
                member_names
            )
