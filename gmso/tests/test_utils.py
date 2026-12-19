import numpy as np
import pytest
import unyt as u

from gmso.core.angle import Angle
from gmso.core.atom import Atom
from gmso.core.bond import Bond
from gmso.core.bond_type import BondType
from gmso.core.dihedral import Dihedral
from gmso.core.topology import Topology
from gmso.utils.geometry import moment_of_inertia
from gmso.utils.io import run_from_ipython
from gmso.utils.misc import unyt_to_hashable
from gmso.utils.sorting import sort_connection_members, sort_connection_strings
from gmso.utils.topology_ops import copy_connections


def test_unyt_to_hashable():
    hash(unyt_to_hashable(None))
    hash(unyt_to_hashable(1 * u.nm))
    hash(unyt_to_hashable([4, 4] * u.nm))

    assert hash(unyt_to_hashable(1 * u.nm)) == hash(unyt_to_hashable(10 * u.angstrom))
    assert hash(unyt_to_hashable(1 * u.kg)) == hash(unyt_to_hashable(1000 * u.g))

    assert hash(unyt_to_hashable(1 * u.nm)) != hash(unyt_to_hashable(1.01 * u.nm))
    assert hash(unyt_to_hashable(1 * u.nm)) != hash(unyt_to_hashable(1.01 * u.second))
    assert hash(unyt_to_hashable(1 * u.nm)) != hash(unyt_to_hashable([1, 1] * u.nm))


def test_has_ipython():
    assert run_from_ipython() is False


def test_sorting():
    with pytest.raises(TypeError):
        sort_connection_members([1])
    atom1 = Atom(name="atom1")
    atom2 = Atom(name="atom2")
    atom3 = Atom(name="atom3")
    atom4 = Atom(name="atom4")

    connect = Dihedral(connection_members=[atom1, atom2, atom3, atom4])
    with pytest.raises(ValueError):
        sort_connection_members(connect, sort_by="error")

    bondList = [atom3.name, atom2.name]
    angleList = [atom3.name, atom2.name, atom1.name]
    dihList = [atom3.name, atom2.name, atom1.name, atom4.name]

    assert sort_connection_strings(bondList) == ("atom2", "atom3")
    assert sort_connection_strings(angleList) == ("atom1", "atom2", "atom3")
    assert sort_connection_strings(dihList) == (
        "atom4",
        "atom1",
        "atom2",
        "atom3",
    )
    assert sort_connection_strings(dihList, improperBool=True) == (
        "atom3",
        "atom1",
        "atom2",
        "atom4",
    )


def test_moment_of_inertia():
    xyz = [
        np.array([-0.5, -0.5, 0]),
        np.array([0.5, -0.5, 0]),
        np.array([0.5, 0.5, 0]),
        np.array([-0.5, 0.5, 0]),
    ]
    tensor = moment_of_inertia(xyz=xyz, masses=np.array([1.0 for i in xyz]))
    assert np.array_equal(tensor, np.array([1, 1, 2]))

    xyz = [
        np.array([0, 0, 0]),
        np.array([1, 0, 0]),
        np.array([1, 1, 0]),
        np.array([0, 1, 0]),
    ]
    tensor = moment_of_inertia(
        xyz=xyz,
        center=np.array((0.5, 0.5, 0)),
        masses=np.array([1.0 for i in xyz]),
    )
    assert np.array_equal(tensor, np.array([1, 1, 2]))


def test_copy_connections():
    top = Topology()
    atom1, atom2, atom3 = [Atom(name=f"atom{i}") for i in range(3)]
    bond_type = BondType()
    bond1 = top.add_connection(
        Bond(connection_members=[atom1, atom2], bond_type=bond_type)
    )
    bond2 = top.add_connection(
        Bond(connection_members=[atom2, atom3], bond_type=bond_type)
    )
    angle = top.add_connection(Angle(connection_members=[atom1, atom2, atom3]))

    copied_top = copy_connections(top, ("bonds",))

    copied_bond1, copied_bond2 = copied_top.bonds
    assert copied_bond1 is not bond1
    assert copied_bond2 is not bond2
    assert copied_bond1.bond_type is not bond_type
    assert copied_bond1.bond_type is copied_bond2.bond_type
    assert copied_top.add_connection(copied_bond1) is copied_bond1
    assert (
        copied_top.add_connection(Angle(connection_members=[atom1, atom2, atom3]))
        is angle
    )


def test_natural_sort_caching():
    from gmso.utils.sorting import _natural_sort_key, natural_sort

    _natural_sort_key.cache_clear()
    first = natural_sort("atom10")
    assert isinstance(first, list)
    assert first == ["atom", 10, ""]

    # Mutating the returned list must not alter cached keys.
    first.append("mutated")
    second = natural_sort("atom10")
    assert second == ["atom", 10, ""]
    assert _natural_sort_key.cache_info().hits >= 1

    # Verify Dihedral tie-breaking when middle atom names are equal.
    a1 = Atom(name="C10")
    a2 = Atom(name="C2")
    a3 = Atom(name="C2")
    a4 = Atom(name="C3")
    dih = Dihedral(connection_members=[a1, a2, a3, a4])
    assert sort_connection_members(dih, sort_by="name") == [a4, a3, a2, a1]
