"""Lightweight read and write proxies over flat NumPy topology arrays.

Each proxy stores only a reference to the backing store and a row index.
Reading or writing an attribute such as ``site.position`` reads or writes
row ``idx`` of the backing array and applies the store's ``unyt`` unit.
"""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
import unyt as u

from gmso.abc.abstract_site import Molecule, Residue
from gmso.core.element import (
    Element,
    element_by_atomic_number,
    element_by_symbol,
)

if TYPE_CHECKING:
    from gmso.core._array_topology.store import ArrayTopologyStore


def _build_element_tables() -> tuple[list[Element | None], np.ndarray]:
    """Build atomic-number lookup tables for Element objects and default masses."""
    by_z: list[Element | None] = [None] * 120
    mass_by_z = np.full(120, np.nan, dtype=np.float32)
    for z in range(1, 119):
        try:
            el = element_by_atomic_number(z)
            by_z[z] = el
            if el is not None and el.mass is not None:
                mass_by_z[z] = float(el.mass.to_value(u.amu))
        except Exception:
            pass
    return by_z, mass_by_z


ELEMENT_BY_Z, ELEMENT_MASS_BY_Z = _build_element_tables()


class SiteProxy:
    """Read and write view of one site row in an ArrayTopologyStore.

    Accessing ``site.position``, ``site.mass``, or ``site.charge`` reads row
    ``idx`` from the backing NumPy array and attaches the store's ``unyt`` unit.
    Assigning to those attributes converts units if needed and writes back
    into the same row without allocating a full ``Atom`` object.
    """

    __slots__ = ("_idx", "_store")

    def __init__(self, store: ArrayTopologyStore, idx: int):
        self._store = store
        self._idx = idx

    @property
    def index(self) -> int:
        return self._idx

    @property
    def name(self) -> str:
        return self._store.name_table[int(self._store.name_ids[self._idx])]

    @name.setter
    def name(self, value: str) -> None:
        self._store.name_ids[self._idx] = self._store.intern_name(str(value))

    @property
    def position(self) -> u.unyt_array:
        return self._store.positions[self._idx].copy() * self._store.positions_unit

    @position.setter
    def position(self, value: Any) -> None:
        if isinstance(value, u.unyt_array):
            arr = value.to_value(self._store.positions_unit)
        else:
            arr = np.asarray(value, dtype=np.float64)
        self._store.positions[self._idx] = arr

    @property
    def mass(self) -> u.unyt_quantity | None:
        val = float(self._store.masses[self._idx])
        if np.isnan(val):
            z = int(self._store.atomic_numbers[self._idx])
            if 0 < z < len(ELEMENT_BY_Z) and ELEMENT_BY_Z[z] is not None:
                return ELEMENT_BY_Z[z].mass
            return None
        return u.unyt_quantity(val, self._store.mass_unit)

    @mass.setter
    def mass(self, value: Any) -> None:
        if value is None:
            self._store.masses[self._idx] = np.nan
        elif isinstance(value, u.unyt_array):
            self._store.masses[self._idx] = np.float32(
                value.to_value(self._store.mass_unit)
            )
        else:
            self._store.masses[self._idx] = np.float32(value)

    @property
    def charge(self) -> u.unyt_quantity | None:
        val = float(self._store.charges[self._idx])
        if np.isnan(val):
            return None
        return u.unyt_quantity(val, self._store.charge_unit)

    @charge.setter
    def charge(self, value: Any) -> None:
        if value is None:
            self._store.charges[self._idx] = np.nan
        elif isinstance(value, u.unyt_array):
            self._store.charges[self._idx] = np.float32(
                value.to_value(self._store.charge_unit)
            )
        else:
            self._store.charges[self._idx] = np.float32(value)

    @property
    def element(self) -> Element | None:
        z = int(self._store.atomic_numbers[self._idx])
        if z <= 0 or z >= len(ELEMENT_BY_Z):
            return None
        return ELEMENT_BY_Z[z]

    @element.setter
    def element(self, value: Element | int | str | None) -> None:
        if value is None:
            self._store.atomic_numbers[self._idx] = 0
        elif isinstance(value, Element):
            self._store.atomic_numbers[self._idx] = np.uint8(value.atomic_number)
        elif isinstance(value, (int, np.integer)):
            self._store.atomic_numbers[self._idx] = np.uint8(value)
        elif isinstance(value, str):
            el = element_by_symbol(value)
            self._store.atomic_numbers[self._idx] = (
                np.uint8(el.atomic_number) if el is not None else 0
            )
        else:
            raise TypeError(f"Unsupported element value: {type(value)}")

    @property
    def atom_type(self) -> Any:
        tid = int(self._store.atom_type_ids[self._idx])
        if tid < 0:
            return None
        return self._store.atom_type_table[tid]

    @atom_type.setter
    def atom_type(self, value: Any) -> None:
        if value is None:
            self._store.atom_type_ids[self._idx] = -1
        else:
            self._store.atom_type_ids[self._idx] = self._store.intern_atom_type(value)

    @property
    def molecule(self) -> Molecule | None:
        mid = int(self._store.molecule_ids[self._idx])
        if mid < 0:
            return None
        return self._store.molecule_table[mid]

    @molecule.setter
    def molecule(self, value: Molecule | None) -> None:
        if value is None:
            self._store.molecule_ids[self._idx] = -1
        else:
            self._store.molecule_ids[self._idx] = self._store.intern_molecule(value)

    @property
    def residue(self) -> Residue | None:
        rid = int(self._store.residue_ids[self._idx])
        if rid < 0:
            return None
        return self._store.residue_table[rid]

    @residue.setter
    def residue(self, value: Residue | None) -> None:
        if value is None:
            self._store.residue_ids[self._idx] = -1
        else:
            self._store.residue_ids[self._idx] = self._store.intern_residue(value)

    @property
    def group(self) -> None:
        return None

    @property
    def label(self) -> str:
        return ""

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, SiteProxy):
            return False
        return self._store is other._store and self._idx == other._idx

    def __hash__(self) -> int:
        return hash((id(self._store), self._idx))

    def __repr__(self) -> str:
        return f"<SiteProxy idx={self._idx} name={self.name!r}>"


class ConnectionProxy:
    """Read and write view of one bond, angle, dihedral, or improper row."""

    __slots__ = ("_idx", "_kind", "_store")

    def __init__(self, store: ArrayTopologyStore, kind: str, idx: int):
        self._store = store
        self._kind = kind
        self._idx = idx

    def _require_kind(self, expected: str) -> None:
        if self._kind != expected:
            raise AttributeError(f"{self._kind} connection has no {expected}_type")

    @property
    def member_indices(self) -> tuple[int, ...]:
        members = self._store.get_member_array(self._kind)
        return tuple(int(x) for x in members[self._idx])

    @property
    def connection_members(self) -> tuple[SiteProxy, ...]:
        members = self._store.get_member_array(self._kind)
        return tuple(SiteProxy(self._store, int(x)) for x in members[self._idx])

    @property
    def connection_type(self) -> Any:
        type_ids, table = self._store.get_type_store(self._kind)
        tid = int(type_ids[self._idx])
        if tid < 0:
            return None
        return table[tid]

    @connection_type.setter
    def connection_type(self, value: Any) -> None:
        type_ids, _ = self._store.get_type_store(self._kind)
        if value is None:
            type_ids[self._idx] = -1
        else:
            type_ids[self._idx] = self._store.intern_connection_type(self._kind, value)

    @property
    def bond_type(self) -> Any:
        self._require_kind("bond")
        return self.connection_type

    @bond_type.setter
    def bond_type(self, value: Any) -> None:
        self._require_kind("bond")
        self.connection_type = value

    @property
    def angle_type(self) -> Any:
        self._require_kind("angle")
        return self.connection_type

    @angle_type.setter
    def angle_type(self, value: Any) -> None:
        self._require_kind("angle")
        self.connection_type = value

    @property
    def dihedral_type(self) -> Any:
        self._require_kind("dihedral")
        return self.connection_type

    @dihedral_type.setter
    def dihedral_type(self, value: Any) -> None:
        self._require_kind("dihedral")
        self.connection_type = value

    @property
    def improper_type(self) -> Any:
        self._require_kind("improper")
        return self.connection_type

    @improper_type.setter
    def improper_type(self, value: Any) -> None:
        self._require_kind("improper")
        self.connection_type = value

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, ConnectionProxy):
            return False
        return (
            self._store is other._store
            and self._kind == other._kind
            and self._idx == other._idx
        )

    def __hash__(self) -> int:
        return hash((id(self._store), self._kind, self._idx))

    def __repr__(self) -> str:
        return (
            f"<ConnectionProxy kind={self._kind!r} idx={self._idx} "
            f"members={self.member_indices}>"
        )


class SiteView(Sequence[SiteProxy]):
    """Lazy sequence view over sites in an ArrayTopologyStore."""

    __slots__ = ("_store",)

    def __init__(self, store: ArrayTopologyStore):
        self._store = store

    def __len__(self) -> int:
        return self._store.n_sites

    def __getitem__(self, index: int | slice) -> SiteProxy | list[SiteProxy]:
        n = self._store.n_sites
        if isinstance(index, slice):
            start, stop, step = index.indices(n)
            return [SiteProxy(self._store, i) for i in range(start, stop, step)]
        if index < 0:
            index += n
        if index < 0 or index >= n:
            raise IndexError(f"Site index {index} out of range for {n} sites")
        return SiteProxy(self._store, int(index))

    def __iter__(self) -> Iterator[SiteProxy]:
        for i in range(self._store.n_sites):
            yield SiteProxy(self._store, i)

    def __contains__(self, item: object) -> bool:
        return (
            isinstance(item, SiteProxy)
            and item._store is self._store
            and 0 <= item._idx < self._store.n_sites
        )

    def index(self, item: object) -> int:
        if isinstance(item, SiteProxy) and item._store is self._store:
            if 0 <= item._idx < self._store.n_sites:
                return item._idx
        raise ValueError(f"{item!r} is not in SiteView")


class ConnectionView(Sequence[ConnectionProxy]):
    """Lazy sequence view over bonds, angles, dihedrals, or impropers."""

    __slots__ = ("_kind", "_store")

    def __init__(self, store: ArrayTopologyStore, kind: str):
        self._store = store
        self._kind = kind

    def __len__(self) -> int:
        return int(self._store.get_member_array(self._kind).shape[0])

    def __getitem__(
        self, index: int | slice
    ) -> ConnectionProxy | list[ConnectionProxy]:
        n = len(self)
        if isinstance(index, slice):
            start, stop, step = index.indices(n)
            return [
                ConnectionProxy(self._store, self._kind, i)
                for i in range(start, stop, step)
            ]
        if index < 0:
            index += n
        if index < 0 or index >= n:
            raise IndexError(f"{self._kind} index {index} out of range for {n}")
        return ConnectionProxy(self._store, self._kind, int(index))

    def __iter__(self) -> Iterator[ConnectionProxy]:
        for i in range(len(self)):
            yield ConnectionProxy(self._store, self._kind, i)

    def __contains__(self, item: object) -> bool:
        return (
            isinstance(item, ConnectionProxy)
            and item._store is self._store
            and item._kind == self._kind
            and 0 <= item._idx < len(self)
        )

    def index(self, item: object) -> int:
        if (
            isinstance(item, ConnectionProxy)
            and item._store is self._store
            and item._kind == self._kind
            and 0 <= item._idx < len(self)
        ):
            return item._idx
        raise ValueError(f"{item!r} is not in ConnectionView")
