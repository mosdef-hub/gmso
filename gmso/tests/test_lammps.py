import copy
import logging
import os

import numpy as np
import pytest
import unyt as u
from unyt.testing import assert_allclose_units

import gmso
from gmso import Topology
from gmso.core.box import Box
from gmso.core.views import PotentialFilters
from gmso.exceptions import EngineIncompatibilityError
from gmso.external import from_parmed, to_parmed
from gmso.formats.formats_registry import UnsupportedFileFormatError
from gmso.tests.base_test import BaseTest
from gmso.tests.utils import get_path

pfilter = PotentialFilters.UNIQUE_SORTED_NAMES


def pair_coeff_rows(filename, section):
    """Return the split coefficient rows of a data file's pair coefficient section."""
    with open(filename) as f:
        lines = f.readlines()
    start = next(i for i, line in enumerate(lines) if line.startswith(section))
    rows = []
    for line in lines[start + 2 :]:
        if not line.strip():
            break
        rows.append(line.split())
    return rows


def compare_lammps_files(line1, line2, skip_linesList=None, offsets=None):
    """Check for line by line equality between lammps files, by any values.

    offsets = [file1: [(start, step)], file2: [(start, step)]
    """

    if skip_linesList is None:
        skip_linesList = []
    length1 = len(line1)
    length2 = len(line2)
    line_counter1 = 0
    line_counter2 = 0
    while True:
        # check for offsets
        if offsets is not None:
            if len(offsets[0]) == 0:
                pass
            elif offsets[0][0][0] == line_counter1:
                line_counter1 += offsets[0][0][1]
                offsets[0].pop(0)
            if len(offsets[1]) == 0:
                pass
            elif offsets[1][0][0] == line_counter2:
                line_counter2 += offsets[1][0][1]
                offsets[1].pop(0)
        if line_counter1 in skip_linesList and line_counter1 == line_counter2:
            line_counter1 += 1
            line_counter2 += 1
            continue
        l1 = line1[line_counter1]
        l2 = line2[line_counter2]
        print(f"############### ({line_counter1}) ({line_counter2})")
        print(l1, l2)

        for arg1, arg2 in zip(l1.split(), l2.split()):
            try:
                comp1 = float(arg1)
                comp2 = float(arg2)
            except ValueError:
                comp1 = str(arg1)
                comp2 = str(arg2)
            if isinstance(comp1, float):
                assert np.isclose(comp1, comp2, 1e-3), (
                    f"The following two lines have not been found to have equality {l1} and {l2}"
                )
        line_counter1 += 1
        line_counter2 += 1
        if line_counter1 >= length1 or line_counter2 >= length2:
            break
    return True


class TestLammpsWriter(BaseTest):
    @pytest.mark.parametrize("fname", ["data.lammps", "data.data", "data.lammpsdata"])
    def test_write_lammps(self, fname, typed_ar_system):
        typed_ar_system.save(fname)

    def test_ethane_lammps_conversion(self, typed_ethane, are_equivalent_topologies):
        typed_ethane.save("ethane.lammps")
        read_top = Topology.load("ethane.lammps")
        assert are_equivalent_topologies(read_top, typed_ethane)

    def test_opls_lammps(self, typed_ethane_opls, are_equivalent_topologies):
        typed_ethane_opls.save("ethane.lammps")
        read_top = Topology.load("ethane.lammps")
        assert are_equivalent_topologies(read_top, typed_ethane_opls)

    def test_water_lammps(self, typed_water_system, are_equivalent_topologies):
        typed_water_system.save("water.lammps")
        read_top = Topology.load("water.lammps")
        assert are_equivalent_topologies(read_top, typed_water_system)

    def test_read_lammps(self):
        filename = get_path("data.lammps")
        gmso.Topology.load(filename)

    def test_read_box(self):
        filename = get_path("data.lammps")
        read = gmso.Topology.load(filename)
        assert read.box == Box(lengths=[1, 1, 1])

    def test_read_n_sites(self, typed_ar_system):
        typed_ar_system.save("ar.lammps")
        read = gmso.Topology.load("ar.lammps")
        assert read.n_sites == 100

    def test_read_mass(self):
        filename = get_path("data.lammps")
        read = gmso.Topology.load(filename)
        masses = [i.mass for i in read.atom_types]

        assert_allclose_units(
            masses, u.unyt_array(1.0079, u.g / u.mol), rtol=1e-5, atol=1e-8
        )

    def test_read_charge(self):
        filename = get_path("data.lammps")
        read = gmso.Topology.load(filename)
        charge = [i.charge for i in read.atom_types]

        assert_allclose_units(charge, u.unyt_array(0, u.C), rtol=1e-5, atol=1e-8)

    def test_read_sigma(self):
        filename = get_path("data.lammps")
        read = gmso.Topology.load(filename)
        lj = next(i.parameters for i in read.atom_types)

        assert_allclose_units(
            lj["sigma"], u.unyt_array(3, u.angstrom), rtol=1e-5, atol=1e-8
        )

    def test_read_epsilon(self):
        filename = get_path("data.lammps")
        read = gmso.Topology.load(filename)
        lj = next(i.parameters for i in read.atom_types)

        assert_allclose_units(
            lj["epsilon"],
            u.unyt_array(0.0717, (u.kcal / u.mol)),
            rtol=1e-5,
            atol=1e-8,
        )

    def test_read_water(self, typed_water_system):
        typed_water_system.save("water.lammps")
        water = gmso.Topology.load("water.lammps")

        assert_allclose_units(
            water.sites[0].charge,
            u.unyt_array(-0.834, u.elementary_charge),
            rtol=1e-5,
            atol=1e-8,
        )
        assert water.n_sites == 3
        assert water.n_connections == 3

    def test_read_lammps_triclinic(self, typed_ar_system):
        typed_ar_system.box = Box(lengths=[1, 1, 1], angles=[60, 90, 120])
        typed_ar_system.save("triclinic.lammps")

        read = gmso.Topology.load("triclinic.lammps")
        assert_allclose_units(
            read.box.lengths,
            u.unyt_array([1, 1, 1], u.nm),
            rtol=1e-5,
            atol=1e-8,
        )
        assert_allclose_units(
            read.box.angles,
            u.unyt_array([60, 90, 120], u.degree),
            rtol=1e-5,
            atol=1e-8,
        )

    def test_read_n_bonds(self, typed_ethane_opls):
        typed_ethane_opls.save("ethane.lammps")
        read = gmso.Topology.load("ethane.lammps")

        assert read.n_bonds == 7

    def test_read_n_angles(self, typed_ethane_opls):
        typed_ethane_opls.save("ethane.lammps")
        read = gmso.Topology.load("ethane.lammps")

        assert read.n_angles == 12

    def test_read_bond_params(self, typed_ethane_opls):
        typed_ethane_opls.save("ethane.lammps")
        read = gmso.Topology.load("ethane.lammps")
        bond_params = [i.parameters for i in read.bond_types(filter_by=pfilter)]

        assert_allclose_units(
            bond_params[0]["k"],
            u.unyt_array(680, (u.kcal / u.mol / u.angstrom / u.angstrom)),
            rtol=1e-5,
            atol=1e-8,
        )
        assert_allclose_units(
            bond_params[0]["r_eq"],
            u.unyt_array(1.09, (u.angstrom)),
            rtol=1e-5,
            atol=1e-8,
        )
        assert_allclose_units(
            bond_params[1]["k"],
            u.unyt_array(536, (u.kcal / u.mol / u.angstrom / u.angstrom)),
            rtol=1e-5,
            atol=1e-8,
        )
        assert_allclose_units(
            bond_params[1]["r_eq"],
            u.unyt_array(1.529, (u.angstrom)),
            rtol=1e-5,
            atol=1e-8,
        )

    def test_read_angle_params(self, typed_ethane_opls):
        typed_ethane_opls.save("ethane.lammps")
        read = gmso.Topology.load("ethane.lammps")
        angle_params = [i.parameters for i in read.angle_types(filter_by=pfilter)]

        assert_allclose_units(
            angle_params[0]["k"],
            u.unyt_array(75, (u.kcal / u.mol / u.radian / u.radian)),
            rtol=1e-5,
            atol=1e-8,
        )
        assert_allclose_units(
            angle_params[0]["theta_eq"],
            u.unyt_array(110.7, (u.degree)),
            rtol=1e-5,
            atol=1e-8,
        )
        assert_allclose_units(
            angle_params[1]["k"],
            u.unyt_array(66, (u.kcal / u.mol / u.radian / u.radian)),
            rtol=1e-5,
            atol=1e-8,
        )
        assert_allclose_units(
            angle_params[1]["theta_eq"],
            u.unyt_array(107.8, (u.degree)),
            rtol=1e-5,
            atol=1e-8,
        )

    def test_read_n_diherals(self, typed_ethane_opls):
        typed_ethane_opls.save("ethane.lammps")
        read = gmso.Topology.load("ethane.lammps")

        assert read.n_dihedrals == 9
        assert len(read.dihedral_types(filter_by=pfilter)) == 1

    # TODO: would be good to create a library of molecules and styles to test
    # Test potential styles that are directly comparable to ParmEd writers.
    def test_lammps_vs_parmed_by_mol(self, typed_ethane):
        """Parmed LAMMPSDATA Compare outputs.

        atom_style = 'full', 'atomic', 'charge', 'molecular'
        unit_style = 'real', 'lj'
        improper_style = "cvff"
        dihedral_style = 'CHARMM', 'OPLS',
        angle_style = 'harmonic', 'urey_bradleys'
        bond_style = 'harmonic
        pair_style = 'lj
        """
        top = typed_ethane
        pmd_top = to_parmed(top)
        top.save("gmso.lammps")
        pmd_top.impropers = []
        with open("gmso.lammps", "r") as f:
            line1 = f.readlines()
        with open(get_path("typed_ethane.lammps"), "r") as f:
            line2 = f.readlines()

        assert compare_lammps_files(
            line1,
            line2,
            skip_linesList=[0],
            offsets=[[[0, 1], ["none", "none"]], [["none", "none"]]],
        )

    @pytest.mark.parametrize("atom_style", ["atomic", "charge"])
    def test_lammps_atomic_styles(self, atom_style, typed_ethane):
        """Test all support styles in lammps writer.
        _______References_______
        See https://docs.lammps.org/atom_style.html for more info.
        """

        typed_ethane.save("gmso.lammps", atom_style=atom_style)
        with open("gmso.lammps", "r") as f:
            lines = f.readlines()
        lines = "".join(lines)
        for connection in ["bonds", "angles", "dihedrals"]:
            assert connection not in lines

    @pytest.mark.parametrize("atom_style", ["molecular", "full"])
    def test_lammps_molecular_styles(self, atom_style, typed_ethane):
        """Test all support styles in lammps writer.
        _______References_______
        See https://docs.lammps.org/atom_style.html for more info.
        """

        typed_ethane.save("gmso.lammps", atom_style=atom_style)
        with open("gmso.lammps", "r") as f:
            lines = f.readlines()
        lines = "".join(lines)
        for connection in ["bonds", "angles", "dihedrals"]:
            assert connection in lines

    def test_lammps_default_conversions(
        self, typed_ethane, harmonic_parmed_types_charmm
    ):
        """Test for parameter intraconversions with potential styles.

        These include:
        bonds: factor of 2 harmonic k
        angles: factor of 2 harmonic k
        dihedrals: RB torsions to OPLS
        impropers: factor of 2 harmonic k
        pairs:
        additional: All styles to zero and none
        """
        typed_ethane.save("opls.lammps")
        with open("opls.lammps", "r") as f:
            lines = f.readlines()
        assert lines[39:42] == [
            "Dihedral Coeffs #OPLSTorsionPotential\n",
            "#\tk1 (kcal/mol)\tk2 (kcal/mol)\tk3 (kcal/mol)\tk4 (kcal/mol)\n",
            "1\t0.000000\t-0.000000\t0.300000\t-0.000000\t# opls_140\topls_135\topls_135\topls_140\n",
        ]

        struc = harmonic_parmed_types_charmm

        top = from_parmed(struc)
        top.save("gmso.lammps")
        assert compare_lammps_files(
            "gmso.lammps",
            "charmm.lammps",
            skip_linesList=[0],
            offsets=[[[0, 1], [17, 1]], []],
        )
        with open("gmso.lammps", "r") as f:
            out_lammps = f.readlines()
        found_impropers = False
        for i, line in enumerate(out_lammps):
            if "Improper Coeffs" in line:
                assert "HarmonicTorsionPotential" in line
                assert "k" in out_lammps[i + 1]
                assert "phi_eq" in out_lammps[i + 1]
                assert len(out_lammps[i + 2].split("#")[0].split()) == 3
                assert out_lammps[i + 2].split("#")[0].split()[0] == "1"
                found_impropers = True
        assert found_impropers

    def test_lammps_strict_true(self, typed_ethane):
        with pytest.raises(EngineIncompatibilityError):
            typed_ethane.save("error.lammps", strict_potentials=True)
        typed_ethane = typed_ethane.convert_potential_styles(
            {
                "dihedrals": "OPLSTorsionPotential",
                "bonds": "LAMMPSHarmonicBondPotential",
                "angles": "LAMMPSHarmonicAnglePotential",
            }
        )
        typed_ethane.save("test2.lammps", strict_potentials=True)

    def test_lammps_export_preserves_bonded_potentials(self, typed_ethane):
        bond_type = typed_ethane.bonds[0].bond_type
        angle_type = typed_ethane.angles[0].angle_type
        original_bond = bond_type.clone()
        original_angle = angle_type.clone()

        typed_ethane.save("before.top")
        typed_ethane.save("ethane.lammps")
        typed_ethane.save("after.top")

        assert typed_ethane.bonds[0].bond_type is bond_type
        assert typed_ethane.angles[0].angle_type is angle_type
        assert bond_type == original_bond
        assert angle_type == original_angle

    # TODO: Need to add a list of forcefield templates to check with
    def test_lammps_potential_styles(self, typed_ethane):
        """Test for parameter handling of potential styles.

        ______Styles______
        The GMSO topology potentials must be written in one of these formats in order to be compatable in lammps
        bond_styles: ["none", "zero", "fene", "gromos", "morse", "harmonic"]
        angle_styles: ["none", "zero", "amoeba", "charmm", "cosine", "fourier", "harmonic"]
        dihedral_styles: ["none", "zero", "charmm", "fourier", "harmonic", "opls", "quadratic"]
        improper_styles: ["none", "zero", "amoeba", "fourier", "harmonic", "umbrella"]
        pair_styles: ["none", "zero", "amoeba", "buck", "coul", "dpd", "gauss", "harmonic", "lj", "mie", "morse", "yukawa"]
        Additional Styles: ['special_bonds']

        _______References_______
         See https://docs.lammps.org/Commands_category.html#force-fields for more info.
        """
        # TODO: Create a library of molecules that use the above styles
        typed_ethane.save("test.lammps")
        # TODO: Read and check test.lammps for correct writing

    @pytest.mark.parametrize(
        "unit_style",
        ["real", "metal", "si", "cgs", "electron", "micro", "nano", "lj"],
    )
    def test_lammps_units(self, typed_ethane, unit_style):
        """Generate topoogy with different units and check the output.
        Supporte styles are: ["real", "lj", "metal", "si", "cgs", "electron", "micro", "nano"]
        _______References_______
        https://docs.lammps.org/units.html
        """
        # check the initial set of units
        from gmso.formats.lammpsdata import get_units
        from gmso.utils.conversions import convert_ryckaert_to_opls
        from gmso.utils.units import LAMMPS_UnitSystems

        base_unyts = LAMMPS_UnitSystems(unit_style)

        # real units should be in: [g/mol, angstroms, fs, kcal/mol, kelvin, electon charge, ...]
        mass_multiplierDict = {
            "si": 1,
            "cgs": 1 / 1000,
            "micro": 1e-15,
            "nano": 1e-21,
        }
        length_multiplierDict = {"si": 1e10, "cgs": 1e8}
        if unit_style in ["si", "cgs", "micro", "nano"]:
            typed_ethane.box.lengths *= length_multiplierDict.get(unit_style, 1)
            for atype in typed_ethane.atom_types:
                atype.mass = 12 * mass_multiplierDict[unit_style] * u.kg
        typed_ethane.save("ethane.lammps", unit_style=unit_style)
        real_top = Topology().load("ethane.lammps", unit_style=unit_style)
        energy_unit = get_units(base_unyts, "energy")
        angle_unit = get_units(base_unyts, "angle_eq")
        length_unit = get_units(base_unyts, "length")
        charge_unit = get_units(base_unyts, "charge")
        assert real_top.dihedrals[0].dihedral_type.parameters["k1"].units == energy_unit
        assert real_top.angles[0].angle_type.parameters["theta_eq"].units == angle_unit
        assert real_top.bonds[0].bond_type.parameters["r_eq"].units == length_unit
        assert real_top.sites[0].charge.units == charge_unit
        if unit_style == "lj":
            largest_eps = max(
                [x.parameters["epsilon"] for x in typed_ethane.atom_types]
            )
            largest_sig = max([x.parameters["sigma"] for x in typed_ethane.atom_types])
            opls_type = convert_ryckaert_to_opls(
                typed_ethane.dihedrals[0].dihedral_type
            )
            assert_allclose_units(
                real_top.dihedrals[0].dihedral_type.parameters["k1"],
                opls_type.parameters["k1"] / largest_eps,
                rtol=1e-5,
                atol=1e-8,
            )
            assert (
                real_top.dihedrals[0].dihedral_type.parameters["k1"]
                == opls_type.parameters["k1"] / largest_eps
            )
            assert_allclose_units(
                real_top.bonds[0].bond_type.parameters["r_eq"],
                (typed_ethane.bonds[0].bond_type.parameters["r_eq"] / largest_sig),
                rtol=1e-5,
                atol=1e-8,
            )

    def test_lammps_errors(self, typed_ethane):
        with pytest.raises(UnsupportedFileFormatError):
            typed_ethane.save("e.lammmps")
        missing_bonds_top = copy.deepcopy(typed_ethane)
        for bond in missing_bonds_top.bonds:
            bond.bond_type = None
        with pytest.raises(AttributeError):
            missing_bonds_top.save("e.lammps")
        with pytest.raises(ValueError):
            typed_ethane.save("e.lammps", unit_style="lj", lj_cfactorsDict={"bonds": 1})
        with pytest.raises(ValueError):
            typed_ethane.save("e.lammps", lj_cfactorsDict={"energy": "kJ/mol"})

        with pytest.raises(ValueError):
            typed_ethane.save("error.lammps", atom_style="None")

        with pytest.raises(ValueError):
            typed_ethane.save("error.lammps", unit_style="None")

    def test_lammps_validate_units(self, typed_methylnitroaniline):
        from gmso.formats.lammpsdata import _validate_unit_compatibility
        from gmso.utils.units import LAMMPS_UnitSystems

        base_unyts = LAMMPS_UnitSystems("si")
        with pytest.raises(AssertionError):
            _validate_unit_compatibility(typed_methylnitroaniline, base_unyts)

        usys = LAMMPS_UnitSystems("real")
        _validate_unit_compatibility(typed_methylnitroaniline, usys)

    def test_units_in_headers(self, typed_ethane):
        """Make sure units are written out properly."""
        typed_ethane.save("ethane.lammps")
        with open("ethane.lammps", "r") as f:
            lines = f.readlines()

        unitsDict = {
            "Pair": {"epsilon": "kcal/mol", "sigma": "Å"},
            "Bond": {"k": "kcal/(mol*Å**2)", "r_eq": "Å"},
            "Angle": {"k": "kcal/(mol*rad**2)", "theta_eq": "degrees"},
            "Dihedral": {"k1": "kcal/mol"},
            "Improper": {"k": "kcal/(mol*rad**2)", "phi_eq": "degrees"},
        }
        for i, line in enumerate(lines):
            if "Coeffs" in line:
                units = lines[i + 1].split(" \n")
                for j in range(len(units[1:-1:2])):
                    assert units[j * 2 + 1] == unitsDict[units[j * 2 + 2]]

    def test_atom_style_printing(self, typed_ethane):
        """Check writers for correctly printing potential eqn."""
        typed_ethane.save("ethane.lammps")
        with open("ethane.lammps", "r") as f:
            lines = f.readlines()

        # read_data reads the comment on a Pair Coeffs line as the pair style
        # name and warns when it does not match the input script's
        stylesDict = {
            "Pair": "lj/cut",
            "Bond": "#LAMMPSHarmonicBondPotential",
            "Angle": "#LAMMPSHarmonicAnglePotential",
            "Dihedral": "#OPLSTorsionPotential",
            "Improper": "#HarmonicImproperPotential",
        }
        for i, line in enumerate(lines):
            if "Coeffs" in line:
                styleLine = line.split()
                assert styleLine[-1] == stylesDict[styleLine[0]]

    def test_lj_passed_units(self, typed_ethane):
        largest_eps = max([x.parameters["epsilon"] for x in typed_ethane.atom_types])
        typed_ethane.save(
            "ethane.lammps",
            unit_style="lj",
            lj_cfactorsDict={"energy": largest_eps * 2},
        )
        with open("ethane.lammps", "r") as f:
            lines = f.readlines()
        start = 0
        end = 1
        for i in range(len(lines)):
            if "Pair Coeffs" in lines[i]:
                start = i
            if start > 0 and lines[i] == "\n":
                end = i
                break
        largest_eps_written = max(
            [obj for obj in (float(x.split()[1]) for x in lines[start + 2 : end])]
        )
        assert largest_eps_written == 0.5

    def test_unit_style_factor(self):
        from gmso.utils.units import LAMMPS_UnitSystems

        for styleStr in [
            "real",
            "metal",
            "si",
            "cgs",
            "electron",
            "micro",
            "nano",
        ]:
            assert LAMMPS_UnitSystems(styleStr).usystem.name == "lammps_" + styleStr
        from gmso.exceptions import NotYetImplementedWarning

        with pytest.raises(NotYetImplementedWarning):
            LAMMPS_UnitSystems("None")

    def test_charmm_style(self, harmonic_parmed_types_charmm):
        top = from_parmed(harmonic_parmed_types_charmm)
        top.save("test.lammps")
        assert os.path.exists("test.lammps")

    def test_charmm_improper_ff(self):
        import mbuild as mb

        ff = gmso.ForceField(get_path("tfa_charmm.xml"))

        cpd = mb.load(get_path("TFA.mol2"))  # TFA Molecule
        cpd.box = mb.Box([2, 2, 2])
        top = cpd.to_gmso()
        from gmso.parameterization import apply

        ptop = apply(top, ff, identify_connections=True)
        ptop.save("test.lammps", unit_style="real", overwrite=True)
        assert compare_lammps_files("test.lammps", get_path("charmm.lammps"))

    def test_gaff_improper_ff(self, gaff_forcefield):
        # GAFF impropers come through as length-1 unyt_arrays rather than
        # scalars; ensure the improper writer handles them.
        import mbuild as mb

        from gmso.parameterization import apply

        benzene = mb.load("c1ccccc1", smiles=True)
        benzene.box = mb.Box([5, 5, 5])
        top = apply(benzene.to_gmso(), gaff_forcefield, identify_connections=True)
        assert top.improper_types

        top.save("gaff.lammps", overwrite=True)
        with open("gaff.lammps") as f:
            lines = f.readlines()

        found_impropers = False
        for i, line in enumerate(lines):
            if "Improper Coeffs" in line:
                found_impropers = True
                coeffs = lines[i + 2].split("#")[0].split()
                assert coeffs[0] == "1"
                # k, n, phi_eq must be written as plain scalars
                assert len(coeffs) == 4
                for value in coeffs[1:]:
                    float(value)
        assert found_impropers

    def test_lammps_fene(self, typed_ethane):
        from gmso.core.bond_type import BondType
        from gmso.lib.potential_templates import PotentialTemplateLibrary

        fene_type = PotentialTemplateLibrary()["LAMMPSFENEBondPotential"]
        params = {
            "K": 1 * u.Unit("kJ / mol / nm**2"),
            "R0": 1 * u.Unit("nm"),
            "epsilon": 1 * u.Unit("kcal / mol"),
            "sigma": 1 * u.Unit("nm"),
        }
        bondtype = BondType.from_template(
            potential_template=fene_type, parameters=params
        )
        bondtype.member_classes = ("CT", "HC")
        bondtype.member_types = ("opls_136", "opls_140")

        for bond in typed_ethane.bonds:
            bond.connection_type = bondtype

        typed_ethane.save("ethane.lammps")
        with open("ethane.lammps", "r") as f:
            lines = f.readlines()
        start = 0
        for i in range(len(lines)):
            if "Bond Coeffs" in lines[i]:
                start = i
            if start > 0 and lines[i] == "\n":
                break
        coeffs = lines[start + 2].split()

        np.testing.assert_allclose(
            float(coeffs[1]), 0.00239
        )  # 0.01/4.184 for kCal/mol/angstrom**2
        np.testing.assert_allclose(float(coeffs[2]), 10)
        np.testing.assert_allclose(float(coeffs[3]), 1)
        np.testing.assert_allclose(float(coeffs[4]), 10)

    def test_gcpm(self):
        import mbuild as mb

        from gmso.parameterization import apply

        posO = np.array([2.5, 2.5, 2.5])
        theta = 104.52 / 180 * np.pi  # rad
        dOH = 0.09572
        dM = 0.027
        posH1 = np.array([dOH, 0, 0]) + posO
        posH2 = np.array([dOH * np.cos(theta), dOH * np.sin(theta), 0]) + posO
        posM = np.array([dM * np.cos(theta / 2), dM * np.sin(theta / 2), 0]) + posO

        # posO = np.array([1.9397813577, 5.6972356033, 22.4183552067]) / 10  # nm
        # posH1 = np.array([1.6442699843, 4.9565922701, 21.8888721369]) / 10
        # posH2 = np.array([1.6248397438, 6.4692075712, 21.9481394044]) / 10
        # posM = np.array([1.7991197323, 5.7044544011, 22.1880028763]) / 10

        cpd = mb.Compound(name="water")
        particle1 = mb.Compound(name="O", element="O", pos=posO)
        particle2 = mb.Compound(name="H", element="H", pos=posH1)
        particle3 = mb.Compound(name="H", element="H", pos=posH2)
        for part in [particle1, particle2, particle3]:
            cpd.add(part)
        cpd.add_bond((particle1, particle2))
        cpd.add_bond((particle1, particle3))
        cpd.box = mb.Box([5, 5, 5])

        top = cpd.to_gmso()
        top.set_rigid("water")
        ff = gmso.ForceField(get_path("gcpm.xml"))

        ptop = apply(top, ff, ignore_params=["angle", "bond"])
        assert ptop.n_virtual_sites == 1
        assert len(ptop.pairpotential_types) == 3
        assert ptop.pairpotential_types[0].name == "GCPMPairPotential"
        assert ptop.n_sites == 3

        v_site = ptop.virtual_sites[0]
        assert v_site.charge.value == -1.226
        assert np.allclose(
            ptop.sites[0].position, posO
        )  # hand validate position of O-site
        assert np.allclose(
            ptop.sites[1].position, posH1
        )  # hand validate position of H1-site
        assert np.allclose(
            ptop.sites[2].position, posH2
        )  # hand validate position of H2-site
        assert np.allclose(v_site.position(), posM)  # hand validate position of M-site
        ptop.save(
            "test.lammps", atom_style="full + dipole + sphere"
        )  # should error, maybe should be gcpm

        expected_file = [
            "\n",
            "\n",
            "4 atoms\n",
            "3 atom types\n",
            "\n",
            "0.000000 50.000000 xlo xhi\n",
            "0.000000 50.000000 ylo yhi\n",
            "0.000000 50.000000 zlo zhi\n",
            "0.000000 0.000000 0.000000 xy xz yz\n",
            "\n",
            "Masses\n",
            "#\tmass (amu)\n",
            "1\t15.999\t# 1\n",
            "2\t1.008\t# 2\n",
            "3\t1e-100\t# 3\n",
            "\n",
            "Pair Coeffs # alpha + epsilon*(-sigma**6/rOO**6 + 6*exp(gamma_exp6*(-rOO/sigma + 1))/gamma_exp6)/(1 - 6/gamma_exp6) + sigmai\n",
            "#\tepsilon (kcal/mol)\tsigma (Å)\tgamma_exp6 (dimensionless)\talpha (Å**3)\tsigmai (Å)\n",
            "1\t1      \t1      \t\t# 0.218592\t3.690000\n",
            "2\t2      \t2      \t\t# 0.000000\t1.000000\n",
            "3\t3      \t3      \t\t# 0.000000\t1.000000\n",
            "\n",
            "Atoms #full + dipole + sphere\n",
            "\n",
            f"1\t1\t{posO[0] * 10:.6f}\t{posO[1] * 10:.6f}\t{round(posO[2] * 10, 6):.6f}\t1\t0.000000\t0.0\t0.0\t0.0\t0.0\t1.0\n",
            f"2\t2\t{posH1[0] * 10:.6f}\t{posH1[1] * 10:.6f}\t{posH1[2] * 10:.6f}\t1\t0.611300\t0.0\t0.0\t0.0\t0.0\t1.0\n",
            f"3\t2\t{posH2[0] * 10:.6f}\t{posH2[1] * 10:.6f}\t{posH2[2] * 10:.6f}\t1\t0.611300\t0.0\t0.0\t0.0\t0.0\t1.0\n",
            f"4\t3\t{posM[0] * 10:.6f}\t{posM[1] * 10:.6f}\t{posM[2] * 10:.6f}\t1\t-1.22600\t0.0\t0.0\t0.01\t0.0\t1.0\n",
        ]
        with open("test.lammps", "r") as f:
            readlines = f.readlines()
        for l1, l2 in zip(readlines[1:], expected_file):
            assert l1.strip() == l2.strip(), (l1, l2)

    def test_box_gcpm(self):
        import mbuild as mb

        from gmso.parameterization import apply

        posO = np.array([0, 0, 0])
        theta = 104.52 / 180 * np.pi  # rad
        dOH = 0.09572
        # dM = 0.027
        posH1 = np.array([dOH, 0, 0])
        posH2 = np.array([dOH * np.cos(theta), dOH * np.sin(theta), 0])

        posO = np.array([1.9397813577, 5.6972356033, 22.4183552067]) / 10  # nm
        posH1 = np.array([1.6442699843, 4.9565922701, 21.8888721369]) / 10
        posH2 = np.array([1.6248397438, 6.4692075712, 21.9481394044]) / 10

        cpd = mb.Compound(name="water")
        particle1 = mb.Compound(name="O", element="O", pos=posO)
        particle2 = mb.Compound(name="H", element="H", pos=posH1)
        particle3 = mb.Compound(name="H", element="H", pos=posH2)
        for part in [particle1, particle2, particle3]:
            cpd.add(part)
        cpd.add_bond((particle1, particle2))
        cpd.add_bond((particle1, particle3))
        box = mb.Box([10, 10, 10])
        n_molecules = 2
        filled_box = mb.fill_box(cpd, n_molecules, box)

        top = filled_box.to_gmso()
        top.set_rigid("water")
        ff = gmso.ForceField(get_path("gcpm.xml"))

        ptop = apply(top, ff, ignore_params=["angle", "bond"])
        assert ptop.n_virtual_sites == n_molecules
        assert len(ptop.pairpotential_types) == 3
        assert ptop.n_sites == 3 * n_molecules
        assert ptop.pairpotential_types[0].name == "GCPMPairPotential"

        ptop.save("test.lammps", atom_style="full + dipole + sphere")
        assert os.path.exists("./test.lammps")  # check that file was correctly run

    def test_lammps_gcpm_mixture(self, capsys):
        import textwrap

        import mbuild as mb

        from gmso.parameterization import apply

        # create system with gcpm water and ethanol
        water = mb.load("O", smiles=True)
        water.name = "Water"
        ethanol = mb.load("CCO", smiles=True)
        ethanol.name = "Ethanol"
        box = mb.fill_box([water, ethanol], [1, 1], box=[3, 3, 3])
        # forcefield with two different forcefields
        ffgcpm = gmso.ForceField(get_path("gcpm.xml"))
        ffgcpm.combining_rule = "geometric"
        ffopls = gmso.ForceField("oplsaa")

        top = box.to_gmso()
        top.set_rigid("Water")
        ptop = apply(
            top,
            {"Water": ffgcpm, "Ethanol": ffopls},
            identify_connections=True,
            ignore_params=["bond", "angle", "dihedral", "improper"],
        )
        ptop.save("out.lammps")
        # Should we just print out pair_styles for lammps input script?
        output_script = """
        pair_style hybrid gcpm lj/cut/coul/cut {r_cut}
        pair_modify mix {mixing} #arithmetic or geometric
        pair_coeff 1 1 gcpm 0.218592 3.690000
        pair_coeff 2 2 gcpm 0.000000 1.000000
        pair_coeff 3 3 gcpm 0.000000 1.000000
        pair_coeff 4 4 lj/cut/coul/cut 0.276144 0.35
        pair_coeff 5 5 lj/cut/coul/cut  0.276144 0.35
        pair_coeff 6 6 lj/cut/coul/cut 0.71128 0.312
        pair_coeff 7 7 lj/cut/coul/cut 0.0 1.0
        pair_coeff 8 8 lj/cut/coul/cut 0.12552 0.25\n"""
        output_script = textwrap.dedent(output_script).strip()
        print(output_script)
        captured_script = capsys.readouterr()
        assert output_script + "\n" == captured_script.out

    def test_pairpotential_lj_override(self, pairpot_one_cross_top):
        pairpot_one_cross_top.box = Box(lengths=[5, 5, 5] * u.nm)
        pairpot_one_cross_top.save("one_cross.lammps", overwrite=True)
        rows = pair_coeff_rows("one_cross.lammps", "PairIJ Coeffs")
        assert len(rows) == 6
        coeffs = {(row[5], row[6]): (float(row[2]), float(row[3])) for row in rows}
        assert coeffs[("_A", "_B")] == pytest.approx(
            (9.11111 / 4.184, 22.2222), rel=1e-4
        )
        # PairIJ Coeffs turns off mixing in LAMMPS, so the rest is mixed here
        assert coeffs[("_A", "_C")] == pytest.approx((0.489898 / 4.184, 4.0), rel=1e-4)
        assert coeffs[("_B", "_C")] == pytest.approx((0.547723 / 4.184, 4.5), rel=1e-4)

    def test_pairpotential_lj_override_all_cross(self, pairpot_all_cross_top):
        pairpot_all_cross_top.box = Box(lengths=[5, 5, 5] * u.nm)
        pairpot_all_cross_top.save("all_cross.lammps", overwrite=True)
        rows = pair_coeff_rows("all_cross.lammps", "PairIJ Coeffs")
        coeffs = {(row[5], row[6]): float(row[3]) for row in rows}
        for pair, sigma in (
            (("_A", "_B"), 2.22222),
            (("_A", "_C"), 3.33333),
            (("_B", "_C"), 4.44444),
        ):
            assert coeffs[pair] == pytest.approx(sigma * 10)

    @pytest.mark.parametrize("explicit_pairs", [False, True])
    @pytest.mark.parametrize("kelvin_name", ["_A", "_C"])
    def test_mixed_kelvin_energy_epsilon(
        self, pairpot_one_cross_top, explicit_pairs, kelvin_name
    ):
        top = pairpot_one_cross_top
        top.box = Box(lengths=[5, 5, 5] * u.nm)
        if not explicit_pairs:
            top.remove_pairpotentialtype(("_A", "_B"))
        atom_types = {atype.name: atype for atype in top.atom_types}
        atom_types[kelvin_name].parameters["epsilon"] = 120 * u.K
        original_parameters = {
            name: copy.deepcopy(atype.parameters) for name, atype in atom_types.items()
        }
        # Expected LAMMPS real-unit energies, independently using unyt's
        # thermal equivalence for the temperature-valued epsilon.
        epsilons = {"_A": 0.4 / 4.184, "_B": 0.5 / 4.184, "_C": 0.6 / 4.184}
        epsilons[kelvin_name] = (120 * u.K).to_value("kcal/mol", equivalence="thermal")

        top.save("mixed_units.lammps")

        if explicit_pairs:
            rows = pair_coeff_rows("mixed_units.lammps", "PairIJ Coeffs")
            coeffs = {(row[5], row[6]): (float(row[2]), float(row[3])) for row in rows}
            assert coeffs[(kelvin_name, kelvin_name)][0] == pytest.approx(
                epsilons[kelvin_name], rel=1e-4
            )
            assert coeffs[("_A", "_C")] == pytest.approx(
                (np.sqrt(epsilons["_A"] * epsilons["_C"]), 4.0), rel=1e-4
            )
            assert coeffs[("_A", "_B")] == pytest.approx(
                (9.11111 / 4.184, 22.2222), rel=1e-4
            )
        else:
            rows = pair_coeff_rows("mixed_units.lammps", "Pair Coeffs")
            coeffs = {row[4]: float(row[1]) for row in rows}
            assert coeffs == pytest.approx(epsilons, rel=1e-4)

        for name, atype in atom_types.items():
            for key, original in original_parameters[name].items():
                assert atype.parameters[key].units == original.units
                assert_allclose_units(atype.parameters[key], original)

    def test_no_pairpotential_types_writes_pair_coeffs(self, typed_ethane):
        typed_ethane.save("ethane.lammps", overwrite=True)
        with open("ethane.lammps") as f:
            contents = f.read()
        assert "PairIJ Coeffs" not in contents
        assert "Pair Coeffs" in contents

    def test_pairpotential_absent_atom_type_skipped(self, pairpot_cg_top):
        # the force field overrides _A-_B, but only _A and _C are in the topology
        top = pairpot_cg_top("ff-pairpot-one-cross.xml", bead_names=("_A", "_C"))
        top.box = Box(lengths=[5, 5, 5] * u.nm)
        assert len(top.pairpotential_types) == 1
        top.save("absent.lammps", overwrite=True)
        with open("absent.lammps") as f:
            assert "PairIJ Coeffs" not in f.read()

    def test_null_atom_type(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-pairpot-null-bead.xml", bead_names=("_A", "_B", "_D"))
        top.box = Box(lengths=[5, 5, 5] * u.nm)
        top.save("null_bead.lammps", overwrite=True)
        rows = pair_coeff_rows("null_bead.lammps", "PairIJ Coeffs")
        coeffs = {(row[5], row[6]): float(row[3]) for row in rows}
        assert coeffs[("_A", "_D")] == pytest.approx(22.2222)
        assert coeffs[("_B", "_D")] == pytest.approx(33.3333)
        assert coeffs[("_D", "_D")] == pytest.approx(44.4444)

    def test_null_atom_type_uncovered_pair_raises(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-pairpot-null-bead.xml", bead_names=("_A", "_B", "_D"))
        top.box = Box(lengths=[5, 5, 5] * u.nm)
        top.remove_pairpotentialtype(("_A", "_D"))
        with pytest.raises(EngineIncompatibilityError, match=r"\('_A', '_D'\)"):
            top.save("uncovered.lammps", overwrite=True)

    def test_duplicate_pairpotential_types_raises(
        self, pairpot_duplicate_top, tmp_path
    ):
        pairpot_duplicate_top.box = Box(lengths=[5, 5, 5] * u.nm)
        target = tmp_path / "duplicate.lammps"
        with pytest.raises(EngineIncompatibilityError, match="more than one"):
            pairpot_duplicate_top.save(target, overwrite=True)
        assert list(tmp_path.iterdir()) == []

    def test_failed_write_leaves_no_file(self, pairpot_cg_top, tmp_path):
        good = pairpot_cg_top("ff-pairpot-null-bead.xml", bead_names=("_A", "_B", "_D"))
        good.box = Box(lengths=[5, 5, 5] * u.nm)
        bad = pairpot_cg_top("ff-pairpot-null-bead.xml", bead_names=("_A", "_B", "_D"))
        bad.box = Box(lengths=[5, 5, 5] * u.nm)
        bad.remove_pairpotentialtype(("_A", "_D"))

        target = tmp_path / "partial.lammps"
        with pytest.raises(EngineIncompatibilityError):
            bad.save(target, overwrite=True)
        assert list(tmp_path.iterdir()) == []

        # an overwrite that fails leaves the file already on disk untouched
        good.save(target, overwrite=True)
        contents = target.read_text()
        with pytest.raises(EngineIncompatibilityError):
            bad.save(target, overwrite=True)
        assert target.read_text() == contents
        assert list(tmp_path.iterdir()) == [target]

    def test_read_pair_coeffs_roundtrip(self, typed_ethane):
        typed_ethane.save("ethane.lammps", overwrite=True)
        read = gmso.Topology.load("ethane.lammps")
        # the writer orders atom types by name, the reader by their lammps index
        written = sorted(
            typed_ethane.atom_types(filter_by=pfilter), key=lambda x: x.name
        )
        for original, parsed in zip(written, read.atom_types(filter_by=pfilter)):
            assert_allclose_units(
                parsed.parameters["sigma"],
                original.parameters["sigma"].in_units(u.angstrom),
                rtol=1e-4,
                atol=1e-8,
            )
            assert_allclose_units(
                parsed.parameters["epsilon"],
                original.parameters["epsilon"].in_units(u.Unit("kcal/mol")),
                rtol=1e-4,
                atol=1e-8,
            )

    def test_read_pairij_coeffs_skipped(self, pairpot_one_cross_top, caplog):
        pairpot_one_cross_top.box = Box(lengths=[5, 5, 5] * u.nm)
        pairpot_one_cross_top.save("one_cross.lammps", overwrite=True)
        with caplog.at_level(logging.WARNING, logger="gmso.formats.lammpsdata"):
            read = gmso.Topology.load("one_cross.lammps")
        assert "PairIJ Coeffs is not supported" in caplog.text

        default_parameters = gmso.AtomType(name="default").parameters
        for atom_type in read.atom_types(filter_by=pfilter):
            for key in ("sigma", "epsilon"):
                assert_allclose_units(
                    atom_type.parameters[key], default_parameters[key]
                )

    def test_read_non_lj_pair_coeffs_skipped(self, typed_ethane, caplog):
        typed_ethane.save("ethane.lammps", overwrite=True)
        with open("ethane.lammps") as f:
            contents = f.read()
        assert "Pair Coeffs # lj/cut" in contents
        # write_data from a buck simulation names its style the same way
        with open("buck.lammps", "w") as f:
            f.write(contents.replace("Pair Coeffs # lj/cut", "Pair Coeffs # buck"))
        with caplog.at_level(logging.WARNING, logger="gmso.formats.lammpsdata"):
            read = gmso.Topology.load("buck.lammps")
        assert "not buck" in caplog.text

        default_parameters = gmso.AtomType(name="default").parameters
        for atom_type in read.atom_types(filter_by=pfilter):
            for key in ("sigma", "epsilon"):
                assert_allclose_units(
                    atom_type.parameters[key], default_parameters[key]
                )

    def test_read_pair_coeffs_expression_comment(self, typed_ethane):
        # GMSO used to write the expression where lammps expects the pair style
        typed_ethane.save("ethane.lammps", overwrite=True)
        with open("ethane.lammps") as f:
            contents = f.read()
        with open("old.lammps", "w") as f:
            f.write(
                contents.replace(
                    "Pair Coeffs # lj/cut",
                    "Pair Coeffs # 4*epsilon*(-sigma**6/r**6 + sigma**12/r**12)",
                )
            )
        read = gmso.Topology.load("old.lammps")
        written = sorted(
            typed_ethane.atom_types(filter_by=pfilter), key=lambda x: x.name
        )
        for original, parsed in zip(written, read.atom_types(filter_by=pfilter)):
            assert_allclose_units(
                parsed.parameters["sigma"],
                original.parameters["sigma"].in_units(u.angstrom),
                rtol=1e-4,
                atol=1e-8,
            )

    def test_pairpotential_hybrid_pair_styles(self, pairpot_cg_top, caplog):
        top = pairpot_cg_top("ff-lj-buckingham.xml", bead_names=("_A", "_K"))
        top.box = Box(lengths=[5, 5, 5] * u.nm)
        with caplog.at_level(logging.INFO, logger="gmso.formats.lammpsdata"):
            top.save("hybrid.lammps", overwrite=True)
        assert "pair_style hybrid buck lj/cut" in caplog.text

        with open("hybrid.lammps") as f:
            # read_data reads this comment as the pair style name and warns on
            # a mismatch, so it holds the style and nothing else
            assert "PairIJ Coeffs # hybrid\n" in f.read()

        rows = pair_coeff_rows("hybrid.lammps", "PairIJ Coeffs")
        assert {(row[0], row[1]): row[2] for row in rows} == {
            ("1", "1"): "lj/cut",
            ("1", "2"): "lj/cut",
            ("2", "2"): "buck",
        }
        # the _A-_K override is Lennard-Jones, so it carries sigma and epsilon
        cross = next(row for row in rows if (row[0], row[1]) == ("1", "2"))
        assert float(cross[4]) == pytest.approx(22.2222, rel=1e-4)
        # buck takes A, rho and C, in that order
        buckingham = next(row for row in rows if row[2] == "buck")
        assert [float(value) for value in buckingham[3:6]] == pytest.approx(
            [23.90057, 0.30000, 239.00574], rel=1e-4
        )

    def test_pairpotential_buckingham_only(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-hoomd-buckingham.xml", bead_names=("_A", "_B"))
        top.box = Box(lengths=[5, 5, 5] * u.nm)
        top.save("buck.lammps", overwrite=True)
        with open("buck.lammps") as f:
            contents = f.read()
        # buck does not combine, so LAMMPS cannot be left to mix the unlike pair
        assert "PairIJ Coeffs" in contents
        assert "hybrid" not in contents

        rows = pair_coeff_rows("buck.lammps", "PairIJ Coeffs")
        assert len(rows) == 3
        assert [float(value) for value in rows[0][2:5]] == pytest.approx(
            [23.90057, 0.30000, 239.00574], rel=1e-4
        )

    def test_lj_units_buckingham(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-lj-buckingham.xml", bead_names=("_A", "_K"))
        top.box = Box(lengths=[5, 5, 5] * u.nm)
        # elementary_charge units are not yet supported with lj units
        for site in top.sites:
            site.charge = 0 * u.C
        # Buckingham A is not an energy scale like epsilon, so there is no default
        with pytest.raises(ValueError, match="lj_cfactorsDict"):
            top.save("hybrid_lj.lammps", unit_style="lj", overwrite=True)

        top.save(
            "hybrid_lj.lammps",
            unit_style="lj",
            lj_cfactorsDict={"length": 0.30 * u.nm, "energy": 0.40 * u.kJ / u.mol},
            overwrite=True,
        )
        rows = pair_coeff_rows("hybrid_lj.lammps", "PairIJ Coeffs")
        assert rows[2][:3] == ["2", "2", "buck"]
        assert [float(value) for value in rows[2][3:6]] == pytest.approx(
            [100.0 / 0.40, 0.03 / 0.30, 0.001 / (0.40 * 0.30**6)], rel=1e-4
        )

    def test_lj_units_pairpotential_reference(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-pairpot-null-bead.xml", bead_names=("_A", "_B", "_D"))
        top.box = Box(lengths=[5, 5, 5] * u.nm)
        # elementary_charge units are not yet supported with lj units
        for site in top.sites:
            site.charge = 0 * u.C
        top.save("null_lj.lammps", unit_style="lj", overwrite=True)

        # _D-_D, a PairPotentialType of the bare _D, has the largest sigma and epsilon
        rows = pair_coeff_rows("null_lj.lammps", "PairIJ Coeffs")
        assert rows[5][:2] == ["3", "3"]
        assert [float(value) for value in rows[5][2:4]] == pytest.approx([1.0, 1.0])
        assert [float(value) for value in rows[0][2:4]] == pytest.approx(
            [0.40 / 9.33333, 0.30 / 4.44444], rel=1e-4
        )

    def test_lj_units_no_lj_atom_types_raises(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-hoomd-buckingham.xml", bead_names=("_A", "_B"))
        top.box = Box(lengths=[5, 5, 5] * u.nm)
        with pytest.raises(ValueError, match="lj_cfactorsDict"):
            top.save("buck_lj.lammps", unit_style="lj", overwrite=True)

    def test_buckingham_uncovered_cross_pair_raises(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-hoomd-buckingham.xml", bead_names=("_A", "_B"))
        top.box = Box(lengths=[5, 5, 5] * u.nm)
        top.remove_pairpotentialtype(("_A", "_B"))
        with pytest.raises(EngineIncompatibilityError, match=r"\('_A', '_B'\)"):
            top.save("uncovered_buck.lammps", overwrite=True)

    def test_cross_expression_uncovered_pair_raises(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-lj-buckingham.xml", bead_names=("_A", "_K"))
        top.box = Box(lengths=[5, 5, 5] * u.nm)
        top.remove_pairpotentialtype(("_A", "_K"))
        with pytest.raises(EngineIncompatibilityError, match=r"\('_A', '_K'\)"):
            top.save("uncovered_cross.lammps", overwrite=True)
