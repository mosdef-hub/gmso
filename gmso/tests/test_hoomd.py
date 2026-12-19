import logging

import hoomd
import numpy as np
import pytest
import unyt as u

from gmso import Box, ForceField
from gmso.external import from_mbuild
from gmso.external.convert_hoomd import (
    to_gsd_snapshot,
    to_hoomd_forcefield,
    to_hoomd_snapshot,
)
from gmso.lib.potential_templates import PotentialTemplateLibrary
from gmso.parameterization import apply
from gmso.tests.base_test import BaseTest
from gmso.tests.utils import get_path
from gmso.utils.io import has_hoomd, has_mbuild, import_

if has_hoomd:
    hoomd = import_("hoomd")
    hoomd_version = hoomd.version.version.split(".")

if has_mbuild:
    mb = import_("mbuild")


def run_hoomd_nvt(snapshot, forces):
    cpu = hoomd.device.CPU()
    sim = hoomd.Simulation(device=cpu)
    sim.create_state_from_snapshot(snapshot)

    integrator = hoomd.md.Integrator(dt=0.0001)
    integrator.forces = list(set().union(*forces.values()))

    temp = 300 * u.K
    kT = temp.to_equivalent("kJ/mol", "thermal").value
    thermostat = hoomd.md.methods.thermostats.MTTK(kT=kT, tau=1.0)
    nvt = hoomd.md.methods.ConstantVolume(
        thermostat=thermostat, filter=hoomd.filter.All()
    )
    integrator.methods.append(nvt)
    sim.operations.integrator = integrator

    sim.state.thermalize_particle_momenta(filter=hoomd.filter.All(), kT=kT)
    thermodynamic_properties = hoomd.md.compute.ThermodynamicQuantities(
        filter=hoomd.filter.All()
    )

    sim.operations.computes.append(thermodynamic_properties)
    return sim


@pytest.mark.skipif(not has_mbuild, reason="mbuild not installed")
class TestGsd(BaseTest):
    def test_rigid_bodies(self):
        ethane = mb.lib.molecules.Ethane()
        box = mb.fill_box(ethane, n_compounds=2, box=[2, 2, 2])
        top = from_mbuild(box)
        for site in top.sites:
            site.molecule.isrigid = True
        top.identify_connections()

        top_no_rigid = from_mbuild(box)
        top_no_rigid.identify_connections()

        rigid_ids = [site.molecule.number for site in top.sites]
        assert set(rigid_ids) == {0, 1}

        snapshot, _, rigid = to_gsd_snapshot(top)
        snapshot.validate()
        snapshot_no_rigid, _refs = to_gsd_snapshot(top_no_rigid)
        # Check that snapshot has rigid particles added
        assert "Ethane" in snapshot.particles.types
        assert "Ethane" not in snapshot_no_rigid.particles.types
        assert snapshot.particles.N - 2 == snapshot_no_rigid.particles.N
        assert np.array_equal(snapshot.particles.typeid[:2], np.array([0, 0]))
        assert np.array_equal(
            snapshot.particles.body[2:10], np.array([0] * ethane.n_particles)
        )
        assert np.array_equal(
            snapshot.particles.body[10:], np.array([1] * ethane.n_particles)
        )
        assert np.allclose(snapshot.particles.mass[0], ethane.mass, atol=1e-2)
        # Check that topology isn't changed by using rigid bodies
        assert snapshot.bonds.N == snapshot_no_rigid.bonds.N
        assert snapshot.angles.N == snapshot_no_rigid.angles.N
        assert snapshot.dihedrals.N == snapshot_no_rigid.dihedrals.N
        # Check if particle indices in snapshot groups are adjusted by N rigid bodies
        for group1, group2 in zip(snapshot.bonds.group, snapshot_no_rigid.bonds.group):
            assert np.array_equal(np.array(group1), np.array(group2) + 2)
        for group1, group2 in zip(
            snapshot.angles.group, snapshot_no_rigid.angles.group
        ):
            assert np.array_equal(np.array(group1), np.array(group2) + 2)
        for group1, group2 in zip(
            snapshot.dihedrals.group, snapshot_no_rigid.dihedrals.group
        ):
            assert np.array_equal(np.array(group1), np.array(group2) + 2)
        for group1, group2 in zip(
            snapshot.impropers.group, snapshot_no_rigid.impropers.group
        ):
            assert np.array_equal(np.array(group1), np.array(group2) + 2)

        for site in top.iter_sites_by_molecule("Ethane"):
            assert site.name in rigid.body["Ethane"]["constituent_types"]

    def test_multiple_rigid_bodies(self, gaff_forcefield):
        ethane = mb.lib.molecules.Ethane()
        benzene = mb.load("c1ccccc1", smiles=True)
        benzene.name = "Benzene"
        box = mb.fill_box([ethane, benzene], n_compounds=[1, 1], box=[2, 2, 2])
        top = from_mbuild(box)
        for site in top.sites:
            site.molecule.isrigid = True
        apply(top, gaff_forcefield, identify_connections=True)

        snapshot, _refs, rigid = to_gsd_snapshot(top)
        snapshot.validate()

        for site in top.iter_sites_by_molecule("Ethane"):
            assert site.atom_type.name in rigid.body["Ethane"]["constituent_types"]

        for site in top.iter_sites_by_molecule("Benzene"):
            assert site.atom_type.name in rigid.body["Benzene"]["constituent_types"]

        assert np.array_equal(np.zeros(8), snapshot.particles.body[2:10])
        assert np.array_equal(np.ones(12), snapshot.particles.body[10:])
        assert round(float(snapshot.particles.mass[0]), 4) == round(
            float(ethane.mass), 4
        )
        assert round(float(snapshot.particles.mass[1]), 4) == round(
            float(benzene.mass), 4
        )

    def test_rigid_bodies_bad_hierarchy(self):
        ethane = mb.lib.molecules.Ethane()
        ethane.name = "ethane"
        benzene = mb.load("c1ccccc1", smiles=True)
        benzene.name = "benzene"
        box = mb.fill_box([ethane, benzene], n_compounds=[1, 1], box=[2, 2, 2])
        top = from_mbuild(box)
        for site in top.sites:
            if site.molecule.name == "benzene":
                site.molecule.isrigid = True
        with pytest.raises(RuntimeError):
            to_gsd_snapshot(top)

    def test_sorting(self):
        methane = mb.load("C", smiles=True)
        top = methane.to_gmso()
        top.identify_connections()
        snap, _ = to_gsd_snapshot(top)
        for group in snap.bonds.group:
            assert group[0] < group[1]
        for group in snap.angles.group:
            assert group[1] == 0
            assert group[0] < group[2]

    def test_nonrigid_particle_order_matches_insertion_order(self):
        """For non-rigid systems, snapshot particle positions must match top.sites
        insertion order.
        """
        methane0 = mb.load("C", smiles=True)
        methane0.name = "methane"
        methane0.translate_to([0.5, 0.5, 0.5])

        ethane0 = mb.load("CC", smiles=True)
        ethane0.name = "ethane"
        ethane0.translate_to([1.5, 1.5, 1.5])

        methane1 = mb.load("C", smiles=True)
        methane1.name = "methane"
        methane1.translate_to([2.5, 2.5, 2.5])

        ethane1 = mb.load("CC", smiles=True)
        ethane1.name = "ethane"
        ethane1.translate_to([3.5, 3.5, 3.5])

        compound = mb.Compound()
        for mol in [methane0, ethane0, methane1, ethane1]:
            compound.add(mol)

        top = from_mbuild(compound)
        sites = list(top.sites)

        snap, _ = to_gsd_snapshot(top, shift_coords=False)

        assert snap.particles.N == len(sites)

        # Snapshot particle i must correspond to sites[i] (insertion order)
        for i, site in enumerate(sites):
            expected = site.position.to_value("nm")
            assert np.allclose(snap.particles.position[i], expected, atol=1e-5)

    def test_same_name_different_size_bond_groups_per_molecule(self):
        """Bond groups must reference only particles belonging to their own molecule
        Layout: methane0 [0-4], methane1 [5-9], ethane0 [10-17], ethane1 [18-25]
        """
        methane = mb.load("C", smiles=True)
        methane.name = "alkane"
        ethane = mb.load("CC", smiles=True)
        ethane.name = "alkane"
        system = mb.fill_box(
            compound=[methane, ethane], n_compounds=[2, 2], box=[5, 5, 5]
        )
        top = system.to_gmso()
        top.identify_connections()

        snap, _ = to_gsd_snapshot(top)

        def bonds_in_range(lo, hi):
            return [g for g in snap.bonds.group if lo <= min(g) and max(g) <= hi]

        # 4 C-H bonds per methane
        assert len(bonds_in_range(0, 4)) == 4
        assert len(bonds_in_range(5, 9)) == 4
        # 7 bonds per ethane (1 C-C + 6 C-H)
        assert len(bonds_in_range(10, 17)) == 7
        assert len(bonds_in_range(18, 25)) == 7


class TestHoomd(BaseTest):
    def test_hoomd_simulation(self):
        compound = mb.load("CCC", smiles=True)
        com_box = mb.packing.fill_box(compound, box=[5, 5, 5], n_compounds=2)
        base_units = {
            "mass": u.g / u.mol,
            "length": u.nm,
            "energy": u.kJ / u.mol,
        }

        top = from_mbuild(com_box)
        top.identify_connections()
        oplsaa = ForceField("oplsaa")
        top = apply(top, oplsaa, remove_untyped=True)

        gmso_snapshot, _ = to_hoomd_snapshot(top, base_units=base_units)
        gmso_forces, _ = to_hoomd_forcefield(
            top,
            r_cut=1.4,
            base_units=base_units,
            pppm_kwargs={"resolution": (64, 64, 64), "order": 7},
        )

        sim = run_hoomd_nvt(gmso_snapshot, gmso_forces)
        sim.run(100)

    def test_hoomd_simulation_auto_scaled(self):
        compound = mb.load("CCC", smiles=True)
        com_box = mb.packing.fill_box(compound, box=[5, 5, 5], n_compounds=2)
        base_units = {
            "mass": u.g / u.mol,
            "length": u.nm,
            "energy": u.kJ / u.mol,
        }

        top = from_mbuild(com_box)
        top.identify_connections()
        oplsaa = ForceField("oplsaa")
        top = apply(top, oplsaa, remove_untyped=True)

        gmso_snapshot, _ = to_hoomd_snapshot(
            top,
            base_units=base_units,
            auto_scale=True,
        )
        gmso_forces, _ = to_hoomd_forcefield(
            top,
            r_cut=1.4,
            base_units=base_units,
            pppm_kwargs={"resolution": (64, 64, 64), "order": 7},
            auto_scale=True,
        )

        sim = run_hoomd_nvt(gmso_snapshot, gmso_forces)
        sim.run(100)

    def test_diff_base_units(self):
        compound = mb.load("CC", smiles=True)
        com_box = mb.packing.fill_box(compound, box=[5, 5, 5], n_compounds=2)
        base_units = {
            "mass": u.amu,
            "length": u.nm,
            "energy": u.kJ / u.mol,
        }

        top = from_mbuild(com_box)
        top.identify_connections()
        oplsaa = ForceField("oplsaa")
        top = apply(top, oplsaa, remove_untyped=True)

        to_hoomd_snapshot(top, base_units=base_units)
        to_hoomd_forcefield(
            top,
            r_cut=1.4,
            base_units=base_units,
            pppm_kwargs={"resolution": (64, 64, 64), "order": 7},
        )

    def test_default_units(self):
        compound = mb.load("CC", smiles=True)
        com_box = mb.packing.fill_box(compound, box=[5, 5, 5], n_compounds=2)
        base_units = {
            "mass": u.amu,
            "length": u.nm,
            "energy": u.kJ / u.mol,
        }

        top = from_mbuild(com_box)
        top.identify_connections()
        oplsaa = ForceField("oplsaa")
        top = apply(top, oplsaa, remove_untyped=True)

        to_hoomd_snapshot(top)
        to_hoomd_forcefield(
            top=top,
            r_cut=1.4,
            pppm_kwargs={"resolution": (64, 64, 64), "order": 7},
            base_units=base_units,
        )

    def test_ff_zero_parameter(self):
        ethane = mb.lib.molecules.Ethane()
        top = from_mbuild(ethane)
        top.identify_connections()
        ff_zero_param = ForceField(get_path("ethane_zero_parameter.xml"))
        top = apply(top, ff_zero_param, remove_untyped=True)
        base_units = {
            "mass": u.g / u.mol,
            "length": u.nm,
            "energy": u.kJ / u.mol,
        }
        gmso_forces, _forces_base_units = to_hoomd_forcefield(
            top,
            r_cut=1.4,
            base_units=base_units,
            pppm_kwargs={"resolution": (64, 64, 64), "order": 7},
        )
        integrator_forces = [
            item for sublist in gmso_forces.values() for item in sublist
        ]
        for force in integrator_forces:
            if isinstance(force, hoomd.md.pair.LJ):
                keys = force.params.param_dict.keys()
                for key in keys:
                    if "opls_135" in list(key):
                        params = force.params.param_dict[key]
                        variables = params.keys()
                        for var in variables:
                            assert params[var] == 0.0

    def test_zero_charges(self):
        compound = mb.load("CC", smiles=True)
        com_box = mb.packing.fill_box(compound, box=[5, 5, 5], n_compounds=2)
        top = from_mbuild(com_box)
        top.identify_connections()
        oplsaa = ForceField("oplsaa")
        top = apply(top, oplsaa, remove_untyped=True)
        for site in top.sites:
            site.charge = 0

        gmso_forces, _ = to_hoomd_forcefield(
            top=top,
            r_cut=1.4,
        )
        for cat in gmso_forces:
            for force in gmso_forces[cat]:
                assert not isinstance(force, hoomd.md.pair.pair.Ewald)
                assert not isinstance(force, hoomd.md.long_range.pppm.Coulomb)
                assert not isinstance(force, hoomd.md.special_pair.Coulomb)

    def test_skip_special_pairs(self):
        compound = mb.load("CC", smiles=True)
        com_box = mb.packing.fill_box(compound, box=[5, 5, 5], n_compounds=2)
        top = from_mbuild(com_box)
        top.identify_connections()
        oplsaa = ForceField("oplsaa")
        oplsaa.scaling_factors["nonBonded14Scale"] = 1  # no special pairs
        oplsaa.scaling_factors["electrostatics14Scale"] = (
            1  # no scaling of special pairs
        )
        top = apply(top, oplsaa, remove_untyped=True)

        gmso_forces, _ = to_hoomd_forcefield(
            top=top,
            r_cut=1.4,
        )
        for force in gmso_forces["nonbonded"]:
            assert not isinstance(force, hoomd.md.special_pair.Coulomb)
            assert not isinstance(force, hoomd.md.special_pair.LJ)
            if isinstance(
                force,
                (
                    hoomd.md.pair.LJ,
                    hoomd.md.long_range.pppm.Coulomb,
                    hoomd.md.pair.Ewald,
                ),
            ):
                assert force.nlist.exclusions == [
                    "bond",
                    "1-3",
                ]  # 1-4 are not excluded here.

    def test_special_pairs(self):
        compound = mb.load("CC", smiles=True)
        com_box = mb.packing.fill_box(compound, box=[5, 5, 5], n_compounds=2)
        top = from_mbuild(com_box)
        top.identify_connections()
        oplsaa = ForceField("oplsaa")
        # use 1-2, 1-3, 1-4 special pairs
        for scale_factor in ["12", "13", "14"]:
            oplsaa.scaling_factors[f"nonBonded{scale_factor}Scale"] = 0.5
            oplsaa.scaling_factors[f"electrostatics{scale_factor}Scale"] = 0.25
        top = apply(top, oplsaa, remove_untyped=True)

        gmso_forces, _ = to_hoomd_forcefield(
            top=top,
            r_cut=1.4,
        )
        for force in gmso_forces["nonbonded"]:
            if isinstance(
                force,
                hoomd.md.pair.LJ,
            ):
                lj_force = force
                break
        for force in gmso_forces["nonbonded"]:
            if isinstance(
                force,
                (
                    hoomd.md.pair.LJ,
                    hoomd.md.long_range.pppm.Coulomb,
                    hoomd.md.pair.Ewald,
                ),
            ):
                assert force.nlist.exclusions == ["bond", "1-3", "1-4"]
            elif isinstance(force, hoomd.md.special_pair.Coulomb):
                for key in force.params:
                    assert force.params[key]["alpha"] == 0.25
            elif isinstance(force, hoomd.md.special_pair.LJ):
                for key in force.params:
                    ljKey = tuple(key.split("-"))
                    assert (
                        force.params[key]["epsilon"]
                        == lj_force.params[ljKey]["epsilon"] * 0.5
                    )

    @pytest.mark.skipif(not has_hoomd, reason="hoomd is not installed")
    @pytest.mark.skipif(not has_mbuild, reason="mbuild not installed")
    @pytest.mark.skipif(
        int(hoomd_version[0]) < 4.5, reason="No periodic impropers in hoomd < 4.5"
    )
    def test_gaff_sim(self, gaff_forcefield):
        base_units = {
            "mass": u.g / u.mol,
            "length": u.nm,
            "energy": u.kJ / u.mol,
        }
        benzene = mb.load("c1ccccc1", smiles=True)
        benzene.box = mb.Box([5, 5, 5])
        top = benzene.to_gmso()
        parameterized_top = apply(top, gaff_forcefield, identify_connections=True)
        assert parameterized_top.is_fully_typed

        snap, _ = to_hoomd_snapshot(parameterized_top, base_units)
        forces, _ = to_hoomd_forcefield(
            parameterized_top,
            r_cut=1.4,
            base_units=base_units,
            pppm_kwargs={"resolution": (64, 64, 64), "order": 7},
        )
        assert forces
        assert snap

        sim = run_hoomd_nvt(snap, forces)
        sim.run(100)

    def test_forces_connections_match(self):
        compound = mb.load("CC", smiles=True)
        com_box = mb.packing.fill_box(compound, box=[5, 5, 5], n_compounds=1)
        base_units = {
            "mass": u.amu,
            "length": u.nm,
            "energy": u.kJ / u.mol,
        }
        top = com_box.to_gmso()
        top.identify_connections()
        ethaneFF = ForceField(get_path("alkanes.xml"))

        top = apply(top, ethaneFF, remove_untyped=True)

        snapshot, _ = to_hoomd_snapshot(top, base_units=base_units)
        assert "CT-HC" in snapshot.bonds.types

        forces, _ = to_hoomd_forcefield(top=top, r_cut=1.4, base_units=base_units)
        assert "CT-HC" in forces["bonds"][0].params

    def test_forces_wildcards(self):
        compound = mb.load("CCCC", smiles=True)
        com_box = mb.packing.fill_box(compound, box=[5, 5, 5], n_compounds=1)
        base_units = {
            "mass": u.amu,
            "length": u.nm,
            "energy": u.kJ / u.mol,
        }
        top = com_box.to_gmso()
        top.identify_connections()
        ethaneFF = ForceField(get_path("alkanes_wildcards.xml"))
        top = apply(top, ethaneFF, remove_untyped=True)

        snapshot, _ = to_hoomd_snapshot(top, base_units=base_units)
        assert "CT-HC" in snapshot.bonds.types

        forces, _ = to_hoomd_forcefield(top=top, r_cut=1.4, base_units=base_units)
        assert "CT-CT-CT-HC" in list(forces["dihedrals"][0].params)
        for conntype in snapshot.dihedrals.types:
            assert conntype in list(forces["dihedrals"][0].params)

    def test_pass_nlist(self):
        from gmso.external.convert_hoomd import get_cell_nlist

        compound = mb.load("CC", smiles=True)
        com_box = mb.packing.fill_box(compound, box=[5, 5, 5], n_compounds=2)
        base_units = {
            "mass": u.amu,
            "length": u.nm,
            "energy": u.kJ / u.mol,
        }

        top = com_box.to_gmso()
        oplsaa = ForceField("oplsaa")
        oplsaa.scaling_factors = {
            "nonBonded12Scale": 0.0,
            "nonBonded13Scale": 0.5,
            "nonBonded14Scale": 1.0,
            "electrostatics12Scale": 1.0,
            "electrostatics13Scale": 0.5,
            "electrostatics14scale": 0,
        }
        top = apply(top, oplsaa, remove_untyped=True, identify_connections=True)
        nlist_nb, nlist_coul = get_cell_nlist(top, buffer=1)

        gmso_forces, _ = to_hoomd_forcefield(
            top,
            r_cut=1.4,
            base_units=base_units,
            pppm_kwargs={"resolution": (32, 32, 32), "order": 5},
            nlist=(nlist_nb, nlist_coul),
        )
        for force in gmso_forces["nonbonded"]:
            if isinstance(force, hoomd.md.pair.LJ):
                assert force.nlist == nlist_nb
                assert list(force.nlist.exclusions) == ["bond", "1-3"]
                assert force.nlist.buffer == 1
            elif isinstance(force, hoomd.md.pair.Ewald):
                assert force.nlist == nlist_coul
                assert list(force.nlist.exclusions) == ["1-3", "1-4"]
                assert force.nlist.buffer == 1
            elif isinstance(force, hoomd.md.long_range.pppm.Coulomb):
                assert force.nlist == nlist_coul
                assert list(force.nlist.exclusions) == ["1-3", "1-4"]
                assert force.nlist.buffer == 1
                assert force.r_cut == 1.4

        oplsaa.scaling_factors = {
            "nonBonded12Scale": 0.0,
            "nonBonded13Scale": 0.0,
            "nonBonded14Scale": 0.5,
            "electrostatics12Scale": 0.0,
            "electrostatics13Scale": 0.0,
            "electrostatics14scale": 0.5,
        }
        top = com_box.to_gmso()
        top = apply(top, oplsaa, remove_untyped=True, identify_connections=True)
        nlist_nb, nlist_coul = get_cell_nlist(top, buffer=1)
        gmso_forces, _forces_base_units = to_hoomd_forcefield(
            top,
            r_cut=1.4,
            base_units=base_units,
            pppm_kwargs={"resolution": (32, 32, 32), "order": 5},
            nlist=nlist_coul,
        )
        for force in gmso_forces["nonbonded"]:
            if isinstance(force, (hoomd.md.pair.LJ, hoomd.md.pair.Ewald)):
                assert force.nlist == nlist_nb
                assert list(force.nlist.exclusions) == ["bond", "1-3", "1-4"]
                assert force.nlist.buffer == 1
            elif isinstance(force, hoomd.md.long_range.pppm.Coulomb):
                assert force.nlist == nlist_nb
                assert list(force.nlist.exclusions) == ["bond", "1-3", "1-4"]
                assert force.nlist.buffer == 1
                assert force.r_cut == 1.4
        with pytest.raises(ValueError):
            to_hoomd_forcefield(
                top,
                r_cut=1.4,
                nlist="Error",
            )

    def test_periodic_impropers(self, typed_ethane):
        from gmso.core.improper_type import ImproperType

        per_torsion = PotentialTemplateLibrary()["PeriodicTorsionPotential"]
        params = {
            "k": 10 * u.Unit("kJ / mol"),
            "phi_eq": 15 * u.Unit("degree"),
            "n": 3 * u.Unit("dimensionless"),
        }
        periodic_dihedral_type = ImproperType.from_template(
            potential_template=per_torsion, parameters=params
        )
        periodic_dihedral_type.member_classes = ("CT", "HC", "HC", "HC")
        typed_ethane.identify_connections()
        for improper in typed_ethane.impropers:
            improper.connection_type = periodic_dihedral_type

        forces, _ = to_hoomd_forcefield(typed_ethane, r_cut=1.2)
        assert forces["impropers"][0].params["CT-HC-HC-HC"]["k"] == 20.0
        assert forces["impropers"][0].params["CT-HC-HC-HC"]["chi0"] == 15 / 180 * np.pi
        assert forces["impropers"][0].params["CT-HC-HC-HC"]["n"] == 3
        assert forces["impropers"][0].params["CT-HC-HC-HC"]["d"] == 1

        per_torsion = PotentialTemplateLibrary()["HOOMDPeriodicDihedralPotential"]
        params = {
            "k": 10 * u.Unit("kJ / mol"),
            "phi0": 15 * u.Unit("degree"),
            "n": 3 * u.Unit("dimensionless"),
            "d": 2 * u.Unit("dimensionless"),
        }
        hoomd_periodic_dihedral_type = ImproperType.from_template(
            potential_template=per_torsion, parameters=params
        )
        hoomd_periodic_dihedral_type.member_classes = ("CT", "HC", "HC", "HC")
        for improper in typed_ethane.impropers:
            improper.connection_type = hoomd_periodic_dihedral_type

        forces, _ = to_hoomd_forcefield(typed_ethane, r_cut=1.2)
        assert forces["impropers"][0].params["CT-HC-HC-HC"]["k"] == 10.0
        assert forces["impropers"][0].params["CT-HC-HC-HC"]["chi0"] == 15 / 180 * np.pi
        assert forces["impropers"][0].params["CT-HC-HC-HC"]["n"] == 3
        assert forces["impropers"][0].params["CT-HC-HC-HC"]["d"] == 2

    def test_fene_bond(self, typed_ethane):
        from gmso.core.bond_type import BondType

        fene_type = PotentialTemplateLibrary()["HOOMDFENEWCABondPotential"]
        params = {
            "k": 1 * u.Unit("kJ / mol / nm**2"),
            "r0": 1 * u.Unit("nm"),
            "epsilon": 1 * u.Unit("kcal / mol"),
            "sigma": 1 * u.Unit("nm"),
            "delta": 1 * u.Unit("angstrom"),
        }
        bondtype = BondType.from_template(
            potential_template=fene_type, parameters=params
        )
        bondtype.member_classes = ("CT", "HC")

        for bond in typed_ethane.bonds:
            bond.connection_type = bondtype

        forces, _ = to_hoomd_forcefield(typed_ethane, r_cut=1.2)
        np.testing.assert_allclose(forces["bonds"][0].params["CT-HC"]["k"], 1)
        np.testing.assert_allclose(forces["bonds"][0].params["CT-HC"]["r0"], 1)
        np.testing.assert_allclose(forces["bonds"][0].params["CT-HC"]["epsilon"], 4.184)
        np.testing.assert_allclose(forces["bonds"][0].params["CT-HC"]["sigma"], 1)
        np.testing.assert_allclose(forces["bonds"][0].params["CT-HC"]["delta"], 0.1)

    def test_no_special(self, ethane):
        oplsaa = ForceField("oplsaa")
        oplsaa.scaling_factors["electrostatics14Scale"] = 0
        oplsaa.scaling_factors["nonBonded14Scale"] = 0

        typed_ethane = apply(ethane, oplsaa)
        # 1-4 lj and charge
        forces, _ = to_hoomd_forcefield(typed_ethane, r_cut=1.2)
        assert len(forces["nonbonded"]) == 3  # no special_pairs forces

    def test_dpd(self, typed_ethane):
        from gmso.core.pairpotential_type import PairPotentialType

        dpd_type = PotentialTemplateLibrary()["HOOMDDPDForce"]
        params = {
            "A": 1 * u.Unit("kJ / mol / nm"),
            "r_cut": 1.2 * u.Unit("nm"),
            "γ": 1.2 * u.amu / u.nm / u.ps,
        }
        typesList = [
            ("opls_135", "opls_140"),
            ("opls_135", "opls_135"),
            ("opls_140", "opls_140"),
        ]
        for types in typesList:
            pairtype = PairPotentialType.from_template(
                potential_template=dpd_type, parameters=params
            )
            pairtype.member_types = types
            typed_ethane.add_pairpotentialtype(pairtype)

        forces, _ = to_hoomd_forcefield(typed_ethane, r_cut=1.2, kT=1)
        for force in forces["nonbonded"]:
            if isinstance(force, hoomd.md.pair.DPD):
                break
        assert force.params[("opls_135", "opls_140")]["A"] == 1
        assert force.r_cut[("opls_135", "opls_140")] == 1.2
        assert force.kT.value == 1
        assert set(typesList) == set(force.params.keys())

    def test_dpd_zero_fill(self, typed_ethane):
        from gmso.core.pairpotential_type import PairPotentialType

        dpd_type = PotentialTemplateLibrary()["HOOMDDPDForce"]
        pairtype = PairPotentialType.from_template(
            potential_template=dpd_type,
            parameters={
                "A": 1 * u.Unit("kJ / mol / nm"),
                "r_cut": 1.2 * u.Unit("nm"),
                "γ": 1.2 * u.amu / u.nm / u.ps,
            },
        )
        pairtype.member_types = ("opls_135", "opls_140")
        typed_ethane.add_pairpotentialtype(pairtype)

        forces, _ = to_hoomd_forcefield(typed_ethane, r_cut=1.2, kT=1)
        dpd = next(f for f in forces["nonbonded"] if isinstance(f, hoomd.md.pair.DPD))
        assert dpd.params[("opls_135", "opls_140")]["A"] == 1
        # the LJ force covers these pairs, so DPD must contribute nothing to them
        for pair in (("opls_135", "opls_135"), ("opls_140", "opls_140")):
            assert dpd.params[pair]["A"] == 0
            assert dpd.params[pair]["gamma"] == 0
            assert dpd.r_cut[pair] == 0

    def test_undefined_type_pair_raises(self):
        from gmso.core.atom import Atom
        from gmso.core.atom_type import AtomType
        from gmso.core.pairpotential_type import PairPotentialType
        from gmso.core.topology import Topology
        from gmso.exceptions import EngineIncompatibilityError
        from gmso.utils.expression import NullPotentialExpression

        lj_type = AtomType(
            name="_A",
            charge=0 * u.elementary_charge,
            mass=1 * u.amu,
            parameters={"sigma": 0.3 * u.nm, "epsilon": 0.4 * u.Unit("kJ/mol")},
            expression="4*epsilon*((sigma/r)**12 - (sigma/r)**6)",
            independent_variables="r",
        )
        null_type = AtomType(
            name="_D",
            charge=0 * u.elementary_charge,
            mass=1 * u.amu,
            potential_expression=NullPotentialExpression(),
        )
        top = Topology()
        for i, atype in enumerate((lj_type, null_type)):
            top.add_site(
                Atom(
                    name=atype.name,
                    position=np.array([i * 0.5, 0.0, 0.0]),
                    atom_type=atype,
                    molecule=("CG", 0),
                )
            )
        top.update_topology()
        # covers (_D, _D) but leaves (_A, _D) defined by nothing
        top.add_pairpotentialtype(
            PairPotentialType(
                name="HOOMDDPDForce",
                expression="A * (1-(r/r_cut)) - γ",
                independent_variables="r",
                parameters={
                    "A": 40.0 * u.N,
                    "r_cut": 1.0 * u.nm,
                    "γ": 8.0 * u.amu / u.s / u.nm,
                },
                member_types=("_D", "_D"),
            )
        )
        with pytest.raises(EngineIncompatibilityError, match=r"\('_A', '_D'\)"):
            to_hoomd_forcefield(top, r_cut=1.2, kT=1)

    def test_two_nonbonded_expressions(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-lj-buckingham.xml", bead_names=("_A", "_K"))
        assert len({str(atype.expression) for atype in top.atom_types}) == 2

        forces, _ = to_hoomd_forcefield(top, r_cut=1.2)
        lj = next(f for f in forces["nonbonded"] if isinstance(f, hoomd.md.pair.LJ))
        buckingham = next(
            f for f in forces["nonbonded"] if isinstance(f, hoomd.md.pair.Buckingham)
        )
        assert lj.params[("_A", "_A")]["sigma"] == pytest.approx(0.30)
        assert lj.params[("_A", "_K")]["sigma"] == pytest.approx(2.22222)
        assert buckingham.params[("_K", "_K")]["A"] == pytest.approx(100.0)

        # each force contributes nothing to the pairs the other one covers
        assert lj.params[("_K", "_K")]["epsilon"] == 0
        assert lj.r_cut[("_K", "_K")] == 0
        for pair in (("_A", "_A"), ("_A", "_K")):
            assert buckingham.params[pair]["A"] == 0
            assert buckingham.r_cut[pair] == 0

    def test_mie_mixing(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-mie.xml", bead_names=("_A", "_B"))
        forces, _ = to_hoomd_forcefield(top, r_cut=1.2)
        mie = next(f for f in forces["nonbonded"] if isinstance(f, hoomd.md.pair.Mie))
        # shared exponents, so the cross pair follows the lorentz combining rule
        assert mie.params[("_A", "_B")]["sigma"] == pytest.approx(0.35)
        assert mie.params[("_A", "_B")]["epsilon"] == pytest.approx(np.sqrt(0.4 * 0.9))
        for pair in (("_A", "_A"), ("_A", "_B"), ("_B", "_B")):
            assert mie.params[pair]["n"] == 12
            assert mie.params[pair]["m"] == 6

    def test_mie_explicit_cross_pair(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-mie-mismatch.xml", bead_names=("_A", "_B"))
        forces, _ = to_hoomd_forcefield(top, r_cut=1.2)
        mie = next(f for f in forces["nonbonded"] if isinstance(f, hoomd.md.pair.Mie))
        assert mie.params[("_A", "_B")]["sigma"] == pytest.approx(2.22222)
        assert mie.params[("_A", "_B")]["epsilon"] == pytest.approx(9.11111)
        assert mie.params[("_A", "_B")]["n"] == 13
        # the atom types keep their own exponents where they pair with themselves
        assert mie.params[("_A", "_A")]["n"] == 12
        assert mie.params[("_B", "_B")]["n"] == 14

    def test_mie_exponent_mismatch_raises(self, pairpot_cg_top):
        from gmso.exceptions import EngineIncompatibilityError

        top = pairpot_cg_top("ff-mie-mismatch.xml", bead_names=("_A", "_B"))
        top.remove_pairpotentialtype(("_A", "_B"))
        assert not top.pairpotential_types
        with pytest.raises(
            EngineIncompatibilityError, match="exponents are not combined"
        ):
            to_hoomd_forcefield(top, r_cut=1.2)

    @pytest.mark.parametrize(
        "fn,pair_class",
        [
            ("ff-lj0804.xml", "LJ0804"),
            ("ff-lj1208.xml", "LJ1208"),
        ],
    )
    def test_lj_variants(self, pairpot_cg_top, fn, pair_class):
        top = pairpot_cg_top(fn, bead_names=("_A", "_B"))
        forces, _ = to_hoomd_forcefield(top, r_cut=1.2)
        force = next(f for f in forces["nonbonded"] if type(f).__name__ == pair_class)
        assert force.params[("_A", "_A")]["sigma"] == pytest.approx(0.30)
        assert force.params[("_B", "_B")]["sigma"] == pytest.approx(0.40)
        assert force.params[("_A", "_B")]["sigma"] == pytest.approx(0.35)
        assert force.params[("_A", "_B")]["epsilon"] == pytest.approx(
            np.sqrt(0.4 * 0.9)
        )

    def test_pairtype_suppresses_mixing_across_expressions(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-cross-expression-pair.xml", bead_names=("_A", "_B"))
        forces, _ = to_hoomd_forcefield(top, r_cut=1.2)
        lj = next(f for f in forces["nonbonded"] if isinstance(f, hoomd.md.pair.LJ))
        buckingham = next(
            f for f in forces["nonbonded"] if isinstance(f, hoomd.md.pair.Buckingham)
        )
        assert buckingham.params[("_A", "_B")]["A"] == pytest.approx(300.0)
        # the pairtype owns this pair, so the atom types must not also mix it
        assert lj.params[("_A", "_B")]["epsilon"] == 0
        assert lj.params[("_A", "_B")]["sigma"] == 0
        assert lj.r_cut[("_A", "_B")] == 0
        # pairs without a pairtype still mix
        assert lj.params[("_A", "_A")]["sigma"] == pytest.approx(0.30)
        assert lj.params[("_B", "_B")]["sigma"] == pytest.approx(0.40)

    def test_pairpotential_absent_atom_type_skipped(self, pairpot_cg_top):
        # the force field has a Buckingham _A-_B pairtype, but only _A is used
        top = pairpot_cg_top("ff-cross-expression-pair.xml", bead_names=("_A",))
        assert len(top.pairpotential_types) == 1
        forces, _ = to_hoomd_forcefield(top, r_cut=1.2)
        pair_forces = [
            f for f in forces["nonbonded"] if isinstance(f, hoomd.md.pair.Pair)
        ]
        assert [type(f) for f in pair_forces] == [hoomd.md.pair.LJ]
        assert list(pair_forces[0].params.keys()) == [("_A", "_A")]

    def test_hoomd_buckingham(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-hoomd-buckingham.xml", bead_names=("_A", "_B"))
        forces, _ = to_hoomd_forcefield(top, r_cut=1.2)
        buckingham = next(
            f for f in forces["nonbonded"] if isinstance(f, hoomd.md.pair.Buckingham)
        )
        assert buckingham.params[("_A", "_A")] == {"A": 100.0, "rho": 0.03, "C": 0.001}
        assert buckingham.params[("_B", "_B")] == {"A": 200.0, "rho": 0.04, "C": 0.002}
        # the cross pair comes only from the PairPotentialType
        assert buckingham.params[("_A", "_B")] == {"A": 300.0, "rho": 0.05, "C": 0.003}

    def test_buckingham_missing_cross_pair_raises(self, pairpot_cg_top):
        from gmso.exceptions import EngineIncompatibilityError

        top = pairpot_cg_top("ff-hoomd-buckingham.xml", bead_names=("_A", "_B"))
        top.remove_pairpotentialtype(("_A", "_B"))
        with pytest.raises(EngineIncompatibilityError, match="are not combined"):
            to_hoomd_forcefield(top, r_cut=1.2)

    def test_pairpotential_lj_override(self, pairpot_one_cross_top):
        forces, _ = to_hoomd_forcefield(pairpot_one_cross_top, r_cut=1.2)
        lj_forces = [f for f in forces["nonbonded"] if isinstance(f, hoomd.md.pair.LJ)]
        assert len(lj_forces) == 1
        lj = lj_forces[0]
        assert lj.params[("_A", "_B")]["sigma"] == pytest.approx(2.22222)
        assert lj.params[("_A", "_B")]["epsilon"] == pytest.approx(9.11111)
        # pairs without an override still follow the lorentz combining rule
        assert lj.params[("_A", "_C")]["sigma"] == pytest.approx(0.40)
        assert lj.params[("_B", "_C")]["sigma"] == pytest.approx(0.45)

    def test_pairpotential_lj_override_all_cross(self, pairpot_all_cross_top):
        forces, _ = to_hoomd_forcefield(pairpot_all_cross_top, r_cut=1.2)
        lj_forces = [f for f in forces["nonbonded"] if isinstance(f, hoomd.md.pair.LJ)]
        assert len(lj_forces) == 1
        lj = lj_forces[0]
        assert lj.params[("_A", "_B")]["sigma"] == pytest.approx(2.22222)
        assert lj.params[("_A", "_C")]["sigma"] == pytest.approx(3.33333)
        assert lj.params[("_B", "_C")]["sigma"] == pytest.approx(4.44444)
        assert lj.params[("_A", "_A")]["sigma"] == pytest.approx(0.30)

    def test_special_pairs_other_expression(self, pairpot_cg_top):
        # 1-4 pairs are _A-_B (Buckingham pairtype) and _X-_X (LJ)
        top = pairpot_cg_top(
            "ff-pairpot-bonded.xml",
            bead_names=("_A", "_X", "_X", "_B", "_X"),
            bonded=True,
        )
        top.box = Box(lengths=[5, 5, 5])
        snapshot, _ = to_hoomd_snapshot(top, base_units=None)
        forces, _ = to_hoomd_forcefield(top, r_cut=1.2)
        special_lj = next(
            f for f in forces["nonbonded"] if isinstance(f, hoomd.md.special_pair.LJ)
        )
        assert special_lj.params["_X-_X"]["sigma"] == pytest.approx(0.35)
        assert special_lj.params["_X-_X"]["epsilon"] == pytest.approx(0.5 * 0.45)
        assert special_lj.params["_A-_B"]["epsilon"] == 0
        assert special_lj.r_cut["_A-_B"] == 0

        sim = run_hoomd_nvt(snapshot, forces)
        sim.run(0)

    def test_special_pairs_null_atom_type(self, pairpot_cg_top):
        top = pairpot_cg_top(
            "ff-pairpot-bonded.xml",
            bead_names=("_A", "_A", "_A", "_D"),
            bonded=True,
        )
        forces, _ = to_hoomd_forcefield(top, r_cut=1.2)
        special_lj = next(
            f for f in forces["nonbonded"] if isinstance(f, hoomd.md.special_pair.LJ)
        )
        assert special_lj.params["_A-_D"]["sigma"] == pytest.approx(0.32)
        assert special_lj.params["_A-_D"]["epsilon"] == pytest.approx(0.5 * 2.0)

    @pytest.mark.parametrize(
        "bead_names,bonded,lj_scale,warned",
        [
            # No bonds, so no pairs are scaled
            (("_A", "_B"), False, None, False),
            # The 1-4 pair _A-_B is Buckingham
            (("_A", "_X", "_X", "_B", "_X"), True, None, True),
            # Only 1-3 pairs are scaled, and they are all LJ
            (("_A", "_X", "_X", "_B", "_X"), True, [0.0, 0.5, 1.0], False),
        ],
    )
    def test_warn_unscalable_scaled_pairs(
        self, pairpot_cg_top, caplog, bead_names, bonded, lj_scale, warned
    ):
        top = pairpot_cg_top(
            "ff-pairpot-bonded.xml", bead_names=bead_names, bonded=bonded
        )
        if lj_scale:
            top.set_lj_scale(lj_scale)
        with caplog.at_level(logging.WARNING, logger="gmso.external.convert_hoomd"):
            to_hoomd_forcefield(top, r_cut=1.2)
        assert ("no special pair force for Buckingham" in caplog.text) == warned
        if warned:
            assert "[('_A', '_B')]" in caplog.text

    @pytest.mark.parametrize(
        "fn,bead_names,sigma,epsilon",
        [
            ("ff-lj0804.xml", ("_A", "_B"), 0.40, 0.90),
            ("ff-lj1208.xml", ("_A", "_B"), 0.40, 0.90),
            ("ff-mie.xml", ("_A", "_B"), 0.40, 0.90),
            # _A-_M is an explicit Lennard-Jones pair between 12-6 and Mie
            ("ff-lj-mie.xml", ("_A", "_M"), 0.45, 0.90),
            # The PairPotentialTypes of the bare _D set the reference
            ("ff-pairpot-null-bead.xml", ("_A", "_B", "_D"), 4.44444, 9.33333),
        ],
    )
    def test_auto_scale_sigma_epsilon_forms(
        self, pairpot_cg_top, fn, bead_names, sigma, epsilon
    ):
        top = pairpot_cg_top(fn, bead_names=bead_names)
        _, base_units = to_hoomd_forcefield(top, r_cut=1.2, auto_scale=True)
        assert base_units["length"].to_value(u.nm) == pytest.approx(sigma)
        assert base_units["energy"].to_value(u.kJ / u.mol) == pytest.approx(epsilon)

    def test_auto_scale_other_expression_raises(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-lj-buckingham.xml", bead_names=("_A", "_K"))
        with pytest.raises(ValueError, match="base_units"):
            to_hoomd_forcefield(top, r_cut=1.2, auto_scale=True)
        # Explicit base units are still accepted
        to_hoomd_forcefield(
            top,
            r_cut=1.2,
            base_units={"length": u.nm, "energy": u.kJ / u.mol, "mass": u.amu},
        )

    def test_partial_base_units_raises(self, pairpot_cg_top):
        top = pairpot_cg_top("ff-pairpot-one-cross.xml")
        with pytest.raises(ValueError, match="missing"):
            to_hoomd_forcefield(
                top, r_cut=1.2, base_units={"length": u.nm, "energy": u.kJ / u.mol}
            )

    def test_rigid_forces(self):
        benzene = mb.load("c1ccccc1", smiles=True)
        benzene.name = "benzene"
        propane = mb.load("CCC", smiles=True)
        propane.name = "propane"
        com_box = mb.packing.fill_box(
            [benzene, propane], box=[5, 5, 5], n_compounds=[2, 2]
        )
        base_units = {
            "mass": u.g / u.mol,
            "length": u.nm,
            "energy": u.kJ / u.mol,
        }

        top = from_mbuild(com_box)
        oplsaa = ForceField("oplsaa")
        top = apply(top, oplsaa, remove_untyped=True)
        for site in top.sites:
            if site.molecule.name == "benzene":
                site.molecule.isrigid = True

        gmso_snapshot, _, rigid_info = to_hoomd_snapshot(top, base_units=base_units)
        gmso_forces, _ = to_hoomd_forcefield(
            top,
            r_cut=1.4,
        )

        for force in gmso_forces["nonbonded"]:
            if isinstance(force, hoomd.md.pair.LJ):
                assert "body" in force.nlist.exclusions
                assert "bond" in force.nlist.exclusions
                assert "1-3" in force.nlist.exclusions
                assert "1-4" in force.nlist.exclusions
                for t in gmso_snapshot.particles.types:
                    assert force.params[("benzene", t)].to_base() == {
                        "epsilon": 0.0,
                        "sigma": 0.0,
                    }
                    assert force.r_cut[("benzene", t)] == 1.4

        assert rigid_info.body["benzene"]["constituent_types"].to_base() == [
            "opls_145",
            "opls_145",
            "opls_145",
            "opls_145",
            "opls_145",
            "opls_145",
            "opls_146",
            "opls_146",
            "opls_146",
            "opls_146",
            "opls_146",
            "opls_146",
        ]
        assert rigid_info.body["propane"] is None

    def test_pairpotential_only_forces(self, dpd_pairpotential):
        assert dpd_pairpotential.pairpotential_types
        gmso_forces, _ = to_hoomd_forcefield(dpd_pairpotential, r_cut=1.2, kT=1)

        # validate that there are no LJ forces
        # validate that there are no charge forces
        for force in gmso_forces["nonbonded"]:
            assert not isinstance(force, hoomd.md.pair.LJ)
            if isinstance(force, hoomd.md.pair.DPD):
                dpd_force = force

        assert "bond" in dpd_force.nlist.exclusions
        assert "1-3" in dpd_force.nlist.exclusions
        assert "1-4" in dpd_force.nlist.exclusions
        assert len(dpd_force.params.keys()) == 3

        expected_potentials = {
            ("_A", "_A"): {"A": 40.0, "gamma": 8.0},
            ("_A", "_B"): {"A": 20.0, "gamma": 1.0},
            ("_B", "_B"): {"A": 20.0, "gamma": 1.0},
        }
        for potential in dpd_pairpotential.pairpotential_types:
            pair = potential.member_types
            assert dpd_force.params[pair].to_base() == expected_potentials[pair]
            assert force.r_cut[pair] == 1

    def test_duplicate_pairpotential_types_raises(self, pairpot_duplicate_top):
        from gmso.exceptions import EngineIncompatibilityError

        with pytest.raises(EngineIncompatibilityError, match="more than one"):
            to_hoomd_forcefield(pairpot_duplicate_top, r_cut=1.2)

    def test_pairpotential_only_missing_pair_raises(self, dpd_pairpotential):
        from gmso.exceptions import EngineIncompatibilityError

        dpd_pairpotential.remove_pairpotentialtype(("_B", "_B"))
        with pytest.raises(EngineIncompatibilityError, match=r"\('_B', '_B'\)"):
            to_hoomd_forcefield(dpd_pairpotential, r_cut=1.2, kT=1)

    @pytest.mark.parametrize("make_rigid", [False, True])
    def test_organize_molecule_info_parity(self, make_rigid):
        import itertools
        from collections import OrderedDict

        from gmso.abc.abstract_site import Molecule
        from gmso.core.atom import Atom
        from gmso.core.topology import Topology
        from gmso.core.virtual_site import VirtualSite
        from gmso.external.convert_hoomd import (
            _organize_generate_topology_molecule_info,
        )

        top = Topology()
        mols = [
            Molecule(name="A", number=0, isrigid_=make_rigid),
            Molecule(name="A", number=1, isrigid_=make_rigid),
            Molecule(name="B", number=-1, isrigid_=False),
            Molecule(name="C", number=0, isrigid_=False),
        ]
        # Interleave sites across molecules to test first-seen ordering.
        site_specs = [
            ("a0_0", mols[0]),
            ("b0_0", mols[2]),
            ("a0_1", mols[0]),
            ("a1_0", mols[1]),
            ("c0_0", mols[3]),
            ("a1_1", mols[1]),
        ]
        for name, mol in site_specs:
            top.add_site(Atom(name=name, molecule=mol))

        vs_a0 = VirtualSite(name="vs_a0", parent_sites=[top.sites[0]], molecule=mols[0])
        vs_b0 = VirtualSite(name="vs_b0", parent_sites=[top.sites[1]], molecule=mols[2])
        top._add_virtual_site(vs_a0)
        top._add_virtual_site(vs_b0)

        mol_dict, index_map, unique_odict = _organize_generate_topology_molecule_info(
            top
        )

        # Reference implementation matching the original per-molecule scan.
        ref_mol_dict = {}
        ref_index_map = {}
        ref_unique_odict = OrderedDict()
        last_mol = None
        for mol in top.unique_site_labels("molecule", name_only=False):
            if mol.name not in ref_mol_dict:
                if last_mol is not None:
                    ref_unique_odict[mol.name] = (
                        ref_unique_odict[last_mol.name] + 1 + max(last_mol.number, 0)
                    )
                else:
                    ref_unique_odict[mol.name] = 0
                ref_mol_dict[mol.name] = []
            ref_mol_dict[mol.name].append(
                list(top.iter_sites_and_virtual_sites(key="molecule", value=mol))
            )
            last_mol = mol

        if any(s.molecule.isrigid for s in top.sites):
            idx = 0
            for name in ref_unique_odict:
                for sites_list in ref_mol_dict[name]:
                    for s in sites_list:
                        ref_index_map[s] = idx
                        idx += 1
        else:
            for idx, s in enumerate(itertools.chain(top.sites, top.virtual_sites)):
                ref_index_map[s] = idx

        assert mol_dict == ref_mol_dict
        assert index_map == ref_index_map
        assert list(unique_odict.items()) == list(ref_unique_odict.items())
