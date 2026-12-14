import logging

import gsd
import gsd.hoomd
import mbuild as mb
import numpy as np
import pytest
import unyt as u

from gmso import Atom, Box, Topology
from gmso.external.convert_mbuild import from_mbuild
from gmso.external.convert_parmed import from_parmed
from gmso.tests.base_test import BaseTest
from gmso.utils.io import get_fn, has_gsd, has_parmed, import_

if has_parmed:
    pmd = import_("parmed")


def _make_charged_topology():
    """Build a small charge-neutral topology sensitive to float32 truncation."""
    top = Topology(name="charged_test")
    top.box = Box(lengths=[2.0, 2.0, 2.0] * u.nm)
    charges = [-0.1, 0.1 / 3, 0.1 / 3, 0.1 / 3]
    for i, q in enumerate(charges):
        top.add_site(
            Atom(
                name=f"A{i}",
                position=[0.2 * i, 0.1 * i, 0.0] * u.nm,
                mass=12.011 * u.amu,
                charge=q * u.elementary_charge,
                molecule=("mol", 0),
            )
        )
    top.update_topology()
    return top


@pytest.mark.skipif(not has_gsd, reason="gsd is not installed")
@pytest.mark.skipif(not has_parmed, reason="ParmEd is not installed")
class TestGsd(BaseTest):
    def test_write_gsd_untyped(self):
        comp = mb.load("CCCC", smiles=True)
        system = mb.fill_box(comp, n_compounds=3, density=100)
        top = from_mbuild(system)
        top.identify_connections()
        top.save("out.gsd")
        with gsd.hoomd.open("out.gsd") as traj:
            snap = traj[0]
            assert all(i in snap.particles.types for i in ["C", "H"])
            assert all(i in snap.bonds.types for i in ["C-C", "C-H"])
            assert all(i in snap.angles.types for i in ["C-C-C", "C-C-H"])
            assert all(i in snap.dihedrals.types for i in ["C-C-C-C", "C-C-C-H"])

    def test_write_gsd(self, hierarchical_compound):
        top = from_mbuild(hierarchical_compound)
        top.save("out.gsd")

    def test_write_gsd_pmd(self):
        top = from_parmed(pmd.load_file(get_fn("ethane.top"), xyz=get_fn("ethane.gro")))
        top.save("out.gsd")

    def test_write_gsd_non_orthogonal(self):
        top = from_parmed(pmd.load_file(get_fn("ethane.top"), xyz=get_fn("ethane.gro")))
        top.box.angles = u.degree * [90, 90, 120]
        top.save("out.gsd")

    def test_write_gsd_default_double_precision(self):
        top = _make_charged_topology()
        base_units = {
            "mass": u.g / u.mol,
            "length": u.nm,
            "energy": u.kJ / u.mol,
        }
        top.save("double.gsd", base_units=base_units)
        with gsd.hoomd.open("double.gsd") as traj:
            snap = traj[0]
            if int(gsd.version.version.split(".")[0]) >= 5:
                assert snap.particles.charge.dtype == np.float64
                assert snap.particles.position.dtype == np.float64
                assert snap.particles.mass.dtype == np.float64
                assert snap.configuration.box.dtype == np.float64
                assert np.isclose(np.sum(snap.particles.charge), 0.0, atol=1e-14)
            else:
                assert snap.particles.charge.dtype == np.float32

    def test_write_gsd_single_precision(self):
        top = _make_charged_topology()
        base_units = {
            "mass": u.g / u.mol,
            "length": u.nm,
            "energy": u.kJ / u.mol,
        }
        top.save("single.gsd", base_units=base_units, precision="single")
        with gsd.hoomd.open("single.gsd") as traj:
            snap = traj[0]
            assert snap.particles.charge.dtype == np.float32
            assert snap.particles.position.dtype == np.float32
            assert snap.particles.mass.dtype == np.float32

    def test_write_gsd_invalid_precision(self):
        top = _make_charged_topology()
        with pytest.raises(ValueError, match="precision"):
            top.save("invalid.gsd", precision="quad")

    def test_write_gsd_legacy_gsd_fallback(self, monkeypatch, caplog):
        top = _make_charged_topology()
        base_units = {
            "mass": u.g / u.mol,
            "length": u.nm,
            "energy": u.kJ / u.mol,
        }
        real_open = gsd.hoomd.open

        def legacy_open(name, mode="r"):
            return real_open(name, mode=mode)

        monkeypatch.setattr(gsd.version, "version", "4.2.0")
        monkeypatch.setattr(gsd.hoomd, "open", legacy_open)

        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="gmso"):
            top.save("legacy_double.gsd", base_units=base_units)
        assert any("gsd >= 5.0" in r.message for r in caplog.records)
        with real_open("legacy_double.gsd") as traj:
            assert traj[0].particles.charge.dtype == np.float32

        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="gmso"):
            top.save("legacy_single.gsd", base_units=base_units, precision="single")
        assert not caplog.records
        with real_open("legacy_single.gsd") as traj:
            assert traj[0].particles.charge.dtype == np.float32
