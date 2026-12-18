"""Columnar (Structure-of-Arrays) backing store for GMSO Topology with lazy proxies."""

from __future__ import annotations

import ctypes
import os
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Iterator, Sequence

import gsd.hoomd
import numpy as np
import unyt as u

from gmso.abc.abstract_site import Molecule, Residue
from gmso.core.box import Box
from gmso.core.element import (
    Element,
    element_by_atomic_number,
    element_by_symbol,
)
from gmso.utils.geometry import coord_shift
from gmso.utils.sorting import _natural_sort_key

_LIB_PATH = Path(tempfile.gettempdir()) / "gmso_soa_bin" / "libgmso_soa_kernels.so"
_CPP_PATH = Path(__file__).resolve().parent / "_soa_kernels.cpp"
_KERNELS: ctypes.CDLL | None = None
_KERNELS_TRIED = False


def _load_kernels() -> ctypes.CDLL | None:
    """Compile (if needed) and load the optional C++ CSR topology kernel library.

    Returns ``None`` when ``GMSO_SOA_PURE_PYTHON=1`` or when a C++ compiler is
    unavailable, in which case ``SoATopology`` uses its pure-NumPy/Python path.
    """
    global _KERNELS, _KERNELS_TRIED
    if os.environ.get("GMSO_SOA_PURE_PYTHON", "").lower() in ("1", "true", "yes"):
        return None
    if _KERNELS_TRIED:
        return _KERNELS

    _KERNELS_TRIED = True
    try:
        need_build = not _LIB_PATH.exists()
        if not need_build and _CPP_PATH.exists():
            need_build = _CPP_PATH.stat().st_mtime > _LIB_PATH.stat().st_mtime

        if need_build:
            if not _CPP_PATH.exists():
                return None
            _LIB_PATH.parent.mkdir(parents=True, exist_ok=True)
            subprocess.run(
                [
                    "g++",
                    "-O3",
                    "-march=native",
                    "-shared",
                    "-fPIC",
                    str(_CPP_PATH),
                    "-o",
                    str(_LIB_PATH),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )

        lib = ctypes.CDLL(str(_LIB_PATH))
    except Exception:
        _KERNELS = None
        return None

    i32_p = ctypes.POINTER(ctypes.c_int32)
    i64_p = ctypes.POINTER(ctypes.c_int64)
    u64_p = ctypes.POINTER(ctypes.c_uint64)

    lib.build_csr_and_count.argtypes = [
        ctypes.c_int32,
        ctypes.c_int32,
        i32_p,
        i64_p,
        i64_p,
        i64_p,
    ]
    lib.build_csr_and_count.restype = ctypes.c_void_p

    lib.fill_connections_and_free.argtypes = [
        ctypes.c_void_p,
        i32_p,
        i32_p,
        i32_p,
        ctypes.c_int64,
    ]
    lib.fill_connections_and_free.restype = None

    lib.compute_pairs_csr.argtypes = [
        ctypes.c_int32,
        ctypes.c_int32,
        i32_p,
        ctypes.c_int64,
        i32_p,
        ctypes.c_int64,
        i32_p,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_int32,
        i64_p,
        i64_p,
        i64_p,
    ]
    lib.compute_pairs_csr.restype = ctypes.c_void_p

    lib.unpack_pairs_and_free.argtypes = [
        ctypes.c_void_p,
        i32_p,
        i32_p,
        i32_p,
    ]
    lib.unpack_pairs_and_free.restype = None

    lib.orient_and_type_connections.argtypes = [
        ctypes.c_int32,
        ctypes.c_int64,
        i32_p,
        i32_p,
        i32_p,
        i32_p,
        i64_p,
    ]
    lib.orient_and_type_connections.restype = ctypes.c_void_p

    lib.unpack_type_table_and_free.argtypes = [
        ctypes.c_void_p,
        u64_p,
    ]
    lib.unpack_type_table_and_free.restype = None

    _KERNELS = lib
    return lib


def _ptr_i32(arr: np.ndarray | None):
    if arr is None or arr.size == 0:
        return ctypes.POINTER(ctypes.c_int32)()
    return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32))


def _ptr_u64(arr: np.ndarray | None):
    if arr is None or arr.size == 0:
        return ctypes.POINTER(ctypes.c_uint64)()
    return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64))


# Pre-cache element lookups by atomic number (0 = unset).
_ELEMENT_BY_Z: list[Element | None] = [None] * 120
_ELEMENT_MASS_BY_Z = np.full(120, np.nan, dtype=np.float32)
for _z in range(1, 119):
    try:
        _el = element_by_atomic_number(_z)
        _ELEMENT_BY_Z[_z] = _el
        if _el is not None and _el.mass is not None:
            _ELEMENT_MASS_BY_Z[_z] = float(_el.mass.to_value(u.amu))
    except Exception:
        pass


class SiteProxy:
    """Lightweight read/write proxy for a single site in a SoATopology."""

    __slots__ = ("_top", "_idx")

    def __init__(self, top: "SoATopology", idx: int):
        self._top = top
        self._idx = idx

    @property
    def index(self) -> int:
        return self._idx

    @property
    def name(self) -> str:
        return self._top.name_table[int(self._top.name_ids[self._idx])]

    @name.setter
    def name(self, value: str) -> None:
        self._top.name_ids[self._idx] = self._top._intern_name(str(value))

    @property
    def position(self) -> u.unyt_array:
        return self._top.positions[self._idx].copy() * self._top.positions_unit

    @position.setter
    def position(self, value: Any) -> None:
        if isinstance(value, u.unyt_array):
            arr = value.to_value(self._top.positions_unit)
        else:
            arr = np.asarray(value, dtype=np.float64)
        self._top.positions[self._idx] = arr

    @property
    def mass(self) -> u.unyt_quantity | None:
        val = float(self._top.masses[self._idx])
        if np.isnan(val):
            z = int(self._top.atomic_numbers[self._idx])
            if z > 0 and _ELEMENT_BY_Z[z] is not None:
                return _ELEMENT_BY_Z[z].mass
            return None
        return u.unyt_quantity(val, self._top.mass_unit)

    @mass.setter
    def mass(self, value: Any) -> None:
        if value is None:
            self._top.masses[self._idx] = np.nan
        elif isinstance(value, u.unyt_array):
            self._top.masses[self._idx] = np.float32(
                value.to_value(self._top.mass_unit)
            )
        else:
            self._top.masses[self._idx] = np.float32(value)

    @property
    def charge(self) -> u.unyt_quantity | None:
        val = float(self._top.charges[self._idx])
        if np.isnan(val):
            return None
        return u.unyt_quantity(val, self._top.charge_unit)

    @charge.setter
    def charge(self, value: Any) -> None:
        if value is None:
            self._top.charges[self._idx] = np.nan
        elif isinstance(value, u.unyt_array):
            self._top.charges[self._idx] = np.float32(
                value.to_value(self._top.charge_unit)
            )
        else:
            self._top.charges[self._idx] = np.float32(value)

    @property
    def element(self) -> Element | None:
        z = int(self._top.atomic_numbers[self._idx])
        if z <= 0 or z >= len(_ELEMENT_BY_Z):
            return None
        return _ELEMENT_BY_Z[z]

    @element.setter
    def element(self, value: Element | int | str | None) -> None:
        if value is None:
            self._top.atomic_numbers[self._idx] = 0
        elif isinstance(value, Element):
            self._top.atomic_numbers[self._idx] = np.uint8(value.atomic_number)
        elif isinstance(value, (int, np.integer)):
            self._top.atomic_numbers[self._idx] = np.uint8(value)
        elif isinstance(value, str):
            el = element_by_symbol(value)
            self._top.atomic_numbers[self._idx] = (
                np.uint8(el.atomic_number) if el is not None else 0
            )
        else:
            raise TypeError(f"Unsupported element value: {type(value)}")

    @property
    def atom_type(self) -> Any:
        tid = int(self._top.atom_type_ids[self._idx])
        if tid < 0:
            return None
        return self._top.atom_type_table[tid]

    @atom_type.setter
    def atom_type(self, value: Any) -> None:
        if value is None:
            self._top.atom_type_ids[self._idx] = -1
        else:
            self._top.atom_type_ids[self._idx] = self._top._intern_atom_type(value)

    @property
    def molecule(self) -> Molecule | None:
        mid = int(self._top.molecule_ids[self._idx])
        if mid < 0:
            return None
        return self._top.molecule_table[mid]

    @molecule.setter
    def molecule(self, value: Molecule | None) -> None:
        if value is None:
            self._top.molecule_ids[self._idx] = -1
        else:
            self._top.molecule_ids[self._idx] = self._top._intern_molecule(value)

    @property
    def residue(self) -> Residue | None:
        rid = int(self._top.residue_ids[self._idx])
        if rid < 0:
            return None
        return self._top.residue_table[rid]

    @residue.setter
    def residue(self, value: Residue | None) -> None:
        if value is None:
            self._top.residue_ids[self._idx] = -1
        else:
            self._top.residue_ids[self._idx] = self._top._intern_residue(value)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, SiteProxy):
            return False
        return self._top is other._top and self._idx == other._idx

    def __hash__(self) -> int:
        return hash((id(self._top), self._idx))

    def __repr__(self) -> str:
        return f"<SiteProxy idx={self._idx} name={self.name!r}>"


class ConnectionProxy:
    """Lightweight read/write proxy for a bond, angle, dihedral, or improper."""

    __slots__ = ("_top", "_kind", "_idx")

    def __init__(self, top: "SoATopology", kind: str, idx: int):
        self._top = top
        self._kind = kind
        self._idx = idx

    @property
    def member_indices(self) -> tuple[int, ...]:
        members = self._top._get_member_array(self._kind)
        return tuple(int(x) for x in members[self._idx])

    @property
    def connection_members(self) -> tuple[SiteProxy, ...]:
        members = self._top._get_member_array(self._kind)
        top = self._top
        return tuple(SiteProxy(top, int(x)) for x in members[self._idx])

    @property
    def connection_type(self) -> Any:
        type_ids, table = self._top._get_type_store(self._kind)
        tid = int(type_ids[self._idx])
        if tid < 0:
            return None
        return table[tid]

    @connection_type.setter
    def connection_type(self, value: Any) -> None:
        type_ids, _ = self._top._get_type_store(self._kind)
        if value is None:
            type_ids[self._idx] = -1
        else:
            type_ids[self._idx] = self._top._intern_connection_type(self._kind, value)

    @property
    def bond_type(self) -> Any:
        if self._kind != "bond":
            raise AttributeError(f"{self._kind} connection has no bond_type")
        return self.connection_type

    @bond_type.setter
    def bond_type(self, value: Any) -> None:
        if self._kind != "bond":
            raise AttributeError(f"{self._kind} connection has no bond_type")
        self.connection_type = value

    @property
    def angle_type(self) -> Any:
        if self._kind != "angle":
            raise AttributeError(f"{self._kind} connection has no angle_type")
        return self.connection_type

    @angle_type.setter
    def angle_type(self, value: Any) -> None:
        if self._kind != "angle":
            raise AttributeError(f"{self._kind} connection has no angle_type")
        self.connection_type = value

    @property
    def dihedral_type(self) -> Any:
        if self._kind != "dihedral":
            raise AttributeError(f"{self._kind} connection has no dihedral_type")
        return self.connection_type

    @dihedral_type.setter
    def dihedral_type(self, value: Any) -> None:
        if self._kind != "dihedral":
            raise AttributeError(f"{self._kind} connection has no dihedral_type")
        self.connection_type = value

    @property
    def improper_type(self) -> Any:
        if self._kind != "improper":
            raise AttributeError(f"{self._kind} connection has no improper_type")
        return self.connection_type

    @improper_type.setter
    def improper_type(self, value: Any) -> None:
        if self._kind != "improper":
            raise AttributeError(f"{self._kind} connection has no improper_type")
        self.connection_type = value

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, ConnectionProxy):
            return False
        return (
            self._top is other._top
            and self._kind == other._kind
            and self._idx == other._idx
        )

    def __hash__(self) -> int:
        return hash((id(self._top), self._kind, self._idx))

    def __repr__(self) -> str:
        return f"<ConnectionProxy kind={self._kind!r} idx={self._idx} members={self.member_indices}>"


class SiteView(Sequence[SiteProxy]):
    """Zero-allocation sequence view over sites in a SoATopology."""

    __slots__ = ("_top",)

    def __init__(self, top: "SoATopology"):
        self._top = top

    def __len__(self) -> int:
        return self._top.n_sites

    def __getitem__(self, index: int | slice) -> SiteProxy | list[SiteProxy]:
        n = self._top.n_sites
        if isinstance(index, slice):
            start, stop, step = index.indices(n)
            return [SiteProxy(self._top, i) for i in range(start, stop, step)]
        if index < 0:
            index += n
        if index < 0 or index >= n:
            raise IndexError(f"Site index {index} out of range for {n} sites")
        return SiteProxy(self._top, int(index))

    def __iter__(self) -> Iterator[SiteProxy]:
        top = self._top
        for i in range(top.n_sites):
            yield SiteProxy(top, i)

    def __contains__(self, item: object) -> bool:
        return (
            isinstance(item, SiteProxy)
            and item._top is self._top
            and 0 <= item._idx < self._top.n_sites
        )


class ConnectionView(Sequence[ConnectionProxy]):
    """Zero-allocation sequence view over bonds, angles, dihedrals, or impropers."""

    __slots__ = ("_top", "_kind")

    def __init__(self, top: "SoATopology", kind: str):
        self._top = top
        self._kind = kind

    def __len__(self) -> int:
        return int(self._top._get_member_array(self._kind).shape[0])

    def __getitem__(self, index: int | slice) -> ConnectionProxy | list[ConnectionProxy]:
        n = len(self)
        if isinstance(index, slice):
            start, stop, step = index.indices(n)
            return [
                ConnectionProxy(self._top, self._kind, i)
                for i in range(start, stop, step)
            ]
        if index < 0:
            index += n
        if index < 0 or index >= n:
            raise IndexError(f"{self._kind} index {index} out of range for {n}")
        return ConnectionProxy(self._top, self._kind, int(index))

    def __iter__(self) -> Iterator[ConnectionProxy]:
        top = self._top
        kind = self._kind
        for i in range(len(self)):
            yield ConnectionProxy(top, kind, i)

    def __contains__(self, item: object) -> bool:
        return (
            isinstance(item, ConnectionProxy)
            and item._top is self._top
            and item._kind == self._kind
            and 0 <= item._idx < len(self)
        )


class SoATopology:
    """Columnar (Structure-of-Arrays) topology with lazy GMSO-compatible proxy views."""

    def __init__(
        self,
        name: str = "Topology",
        box: Box | None = None,
        periodicity: tuple[bool, bool, bool] | None = None,
    ):
        self.name = name
        self.box = box
        self.periodicity = periodicity
        self.scaling_factors = np.array([[0.0, 0.0, 0.5], [0.0, 0.0, 0.5]], dtype=np.float64)

        # Single unit descriptors for columnar site arrays.
        self.positions_unit = u.nm
        self.mass_unit = u.amu
        self.charge_unit = u.elementary_charge

        # Site arrays.
        self.positions = np.empty((0, 3), dtype=np.float64)
        self.masses = np.empty((0,), dtype=np.float32)
        self.charges = np.empty((0,), dtype=np.float32)
        self.atomic_numbers = np.empty((0,), dtype=np.uint8)
        self.name_ids = np.empty((0,), dtype=np.uint16)
        self.atom_type_ids = np.empty((0,), dtype=np.int32)
        self.molecule_ids = np.empty((0,), dtype=np.int32)
        self.residue_ids = np.empty((0,), dtype=np.int32)

        # Flyweight lookup tables for site metadata.
        self.name_table: list[str] = []
        self._name_to_id: dict[str, int] = {}

        self.atom_type_table: list[Any] = []
        self._atom_type_to_id: dict[int, int] = {}

        self.molecule_table: list[Molecule] = []
        self._molecule_to_id: dict[Molecule, int] = {}

        self.residue_table: list[Residue] = []
        self._residue_to_id: dict[Residue, int] = {}

        # Connection arrays.
        self.bond_members = np.empty((0, 2), dtype=np.int32)
        self.bond_type_ids = np.empty((0,), dtype=np.int32)
        self.bond_type_table: list[Any] = []
        self._bond_type_to_id: dict[int, int] = {}

        self.angle_members = np.empty((0, 3), dtype=np.int32)
        self.angle_type_ids = np.empty((0,), dtype=np.int32)
        self.angle_type_table: list[Any] = []
        self._angle_type_to_id: dict[int, int] = {}

        self.dihedral_members = np.empty((0, 4), dtype=np.int32)
        self.dihedral_type_ids = np.empty((0,), dtype=np.int32)
        self.dihedral_type_table: list[Any] = []
        self._dihedral_type_to_id: dict[int, int] = {}

        self.improper_members = np.empty((0, 4), dtype=np.int32)
        self.improper_type_ids = np.empty((0,), dtype=np.int32)
        self.improper_type_table: list[Any] = []
        self._improper_type_to_id: dict[int, int] = {}

        # Cached lazy views (zero per-element allocation).
        self._sites_view = SiteView(self)
        self._bonds_view = ConnectionView(self, "bond")
        self._angles_view = ConnectionView(self, "angle")
        self._dihedrals_view = ConnectionView(self, "dihedral")
        self._impropers_view = ConnectionView(self, "improper")

    # ------------------------------------------------------------------
    # Interning helpers for flyweight tables
    # ------------------------------------------------------------------
    def _intern_name(self, name: str) -> int:
        nid = self._name_to_id.get(name)
        if nid is None:
            nid = len(self.name_table)
            self.name_table.append(name)
            self._name_to_id[name] = nid
        return nid

    def _intern_atom_type(self, atom_type: Any) -> int:
        key = id(atom_type)
        tid = self._atom_type_to_id.get(key)
        if tid is None:
            tid = len(self.atom_type_table)
            self.atom_type_table.append(atom_type)
            self._atom_type_to_id[key] = tid
        return tid

    def _intern_molecule(self, molecule: Molecule) -> int:
        mid = self._molecule_to_id.get(molecule)
        if mid is None:
            mid = len(self.molecule_table)
            self.molecule_table.append(molecule)
            self._molecule_to_id[molecule] = mid
        return mid

    def _intern_residue(self, residue: Residue) -> int:
        rid = self._residue_to_id.get(residue)
        if rid is None:
            rid = len(self.residue_table)
            self.residue_table.append(residue)
            self._residue_to_id[residue] = rid
        return rid

    def _get_member_array(self, kind: str) -> np.ndarray:
        if kind == "bond":
            return self.bond_members
        if kind == "angle":
            return self.angle_members
        if kind == "dihedral":
            return self.dihedral_members
        if kind == "improper":
            return self.improper_members
        raise ValueError(f"Unknown connection kind: {kind}")

    def _get_type_store(self, kind: str) -> tuple[np.ndarray, list[Any]]:
        if kind == "bond":
            return self.bond_type_ids, self.bond_type_table
        if kind == "angle":
            return self.angle_type_ids, self.angle_type_table
        if kind == "dihedral":
            return self.dihedral_type_ids, self.dihedral_type_table
        if kind == "improper":
            return self.improper_type_ids, self.improper_type_table
        raise ValueError(f"Unknown connection kind: {kind}")

    def _intern_connection_type(self, kind: str, conn_type: Any) -> int:
        if kind == "bond":
            table, mapping = self.bond_type_table, self._bond_type_to_id
        elif kind == "angle":
            table, mapping = self.angle_type_table, self._angle_type_to_id
        elif kind == "dihedral":
            table, mapping = self.dihedral_type_table, self._dihedral_type_to_id
        elif kind == "improper":
            table, mapping = self.improper_type_table, self._improper_type_to_id
        else:
            raise ValueError(f"Unknown connection kind: {kind}")

        key = id(conn_type)
        tid = mapping.get(key)
        if tid is None:
            tid = len(table)
            table.append(conn_type)
            mapping[key] = tid
        return tid

    # ------------------------------------------------------------------
    # O(1) counts and lazy views
    # ------------------------------------------------------------------
    @property
    def n_sites(self) -> int:
        return int(self.positions.shape[0])

    @property
    def n_bonds(self) -> int:
        return int(self.bond_members.shape[0])

    @property
    def n_angles(self) -> int:
        return int(self.angle_members.shape[0])

    @property
    def n_dihedrals(self) -> int:
        return int(self.dihedral_members.shape[0])

    @property
    def n_impropers(self) -> int:
        return int(self.improper_members.shape[0])

    @property
    def n_connections(self) -> int:
        return self.n_bonds + self.n_angles + self.n_dihedrals + self.n_impropers

    @property
    def sites(self) -> SiteView:
        return self._sites_view

    @property
    def bonds(self) -> ConnectionView:
        return self._bonds_view

    @property
    def angles(self) -> ConnectionView:
        return self._angles_view

    @property
    def dihedrals(self) -> ConnectionView:
        return self._dihedrals_view

    @property
    def impropers(self) -> ConnectionView:
        return self._impropers_view

    def get_index(self, site: SiteProxy) -> int:
        if isinstance(site, SiteProxy) and site._top is self:
            return site._idx
        raise ValueError(f"Site {site!r} does not belong to this SoATopology")

    # ------------------------------------------------------------------
    # Memory accounting
    # ------------------------------------------------------------------
    @property
    def nbytes(self) -> int:
        return (
            self.positions.nbytes
            + self.masses.nbytes
            + self.charges.nbytes
            + self.atomic_numbers.nbytes
            + self.name_ids.nbytes
            + self.atom_type_ids.nbytes
            + self.molecule_ids.nbytes
            + self.residue_ids.nbytes
            + self.bond_members.nbytes
            + self.bond_type_ids.nbytes
            + self.angle_members.nbytes
            + self.angle_type_ids.nbytes
            + self.dihedral_members.nbytes
            + self.dihedral_type_ids.nbytes
            + self.improper_members.nbytes
            + self.improper_type_ids.nbytes
        )

    def memory_report(self) -> dict[str, float]:
        site_bytes = (
            self.positions.nbytes
            + self.masses.nbytes
            + self.charges.nbytes
            + self.atomic_numbers.nbytes
            + self.name_ids.nbytes
            + self.atom_type_ids.nbytes
            + self.molecule_ids.nbytes
            + self.residue_ids.nbytes
        )
        conn_bytes = self.nbytes - site_bytes
        n = max(self.n_sites, 1)
        return {
            "site_bytes": float(site_bytes),
            "connection_bytes": float(conn_bytes),
            "total_bytes": float(self.nbytes),
            "site_bytes_per_atom": site_bytes / n,
            "connection_bytes_per_atom": conn_bytes / n,
            "total_bytes_per_atom": self.nbytes / n,
        }

    # ------------------------------------------------------------------
    # Constructors: from_arrays and from_mbuild
    # ------------------------------------------------------------------
    @classmethod
    def from_arrays(
        cls,
        positions: np.ndarray,
        bond_members: np.ndarray | None = None,
        *,
        names: Sequence[str] | None = None,
        name_ids: np.ndarray | None = None,
        name_table: list[str] | None = None,
        masses: np.ndarray | None = None,
        charges: np.ndarray | None = None,
        atomic_numbers: np.ndarray | None = None,
        atom_type_ids: np.ndarray | None = None,
        atom_type_table: list[Any] | None = None,
        molecule_ids: np.ndarray | None = None,
        molecule_table: list[Molecule] | None = None,
        residue_ids: np.ndarray | None = None,
        residue_table: list[Residue] | None = None,
        box: Box | None = None,
        periodicity: tuple[bool, bool, bool] | None = None,
        name: str = "Topology",
    ) -> "SoATopology":
        """Construct a SoATopology directly from NumPy arrays with zero object overhead."""
        top = cls(name=name, box=box, periodicity=periodicity)
        pos = np.ascontiguousarray(positions, dtype=np.float64)
        if pos.ndim != 2 or pos.shape[1] != 3:
            raise ValueError(f"positions must have shape (N, 3), got {pos.shape}")
        n_sites = pos.shape[0]
        top.positions = pos

        if atomic_numbers is not None:
            top.atomic_numbers = np.ascontiguousarray(atomic_numbers, dtype=np.uint8)
        else:
            top.atomic_numbers = np.zeros(n_sites, dtype=np.uint8)

        if masses is not None:
            top.masses = np.ascontiguousarray(masses, dtype=np.float32)
        else:
            # Fill from element mass where atomic_number > 0, else NaN.
            top.masses = _ELEMENT_MASS_BY_Z[top.atomic_numbers].copy()

        if charges is not None:
            top.charges = np.ascontiguousarray(charges, dtype=np.float32)
        else:
            top.charges = np.full(n_sites, np.nan, dtype=np.float32)

        if name_ids is not None and name_table is not None:
            top.name_ids = np.ascontiguousarray(name_ids, dtype=np.uint16)
            top.name_table = list(name_table)
            top._name_to_id = {s: i for i, s in enumerate(top.name_table)}
        elif names is not None:
            ids = np.empty(n_sites, dtype=np.uint16)
            for i, s in enumerate(names):
                ids[i] = top._intern_name(s)
            top.name_ids = ids
        else:
            top._intern_name("Atom")
            top.name_ids = np.zeros(n_sites, dtype=np.uint16)

        if atom_type_ids is not None:
            top.atom_type_ids = np.ascontiguousarray(atom_type_ids, dtype=np.int32)
            if atom_type_table is not None:
                top.atom_type_table = list(atom_type_table)
                top._atom_type_to_id = {
                    id(at): i for i, at in enumerate(top.atom_type_table)
                }
        else:
            top.atom_type_ids = np.full(n_sites, -1, dtype=np.int32)

        if molecule_ids is not None:
            top.molecule_ids = np.ascontiguousarray(molecule_ids, dtype=np.int32)
            if molecule_table is not None:
                top.molecule_table = list(molecule_table)
                top._molecule_to_id = {
                    m: i for i, m in enumerate(top.molecule_table)
                }
        else:
            top.molecule_ids = np.full(n_sites, -1, dtype=np.int32)

        if residue_ids is not None:
            top.residue_ids = np.ascontiguousarray(residue_ids, dtype=np.int32)
            if residue_table is not None:
                top.residue_table = list(residue_table)
                top._residue_to_id = {
                    r: i for i, r in enumerate(top.residue_table)
                }
        else:
            top.residue_ids = np.full(n_sites, -1, dtype=np.int32)

        if bond_members is not None and len(bond_members) > 0:
            bm = np.ascontiguousarray(bond_members, dtype=np.int32)
            if bm.ndim != 2 or bm.shape[1] != 2:
                raise ValueError(f"bond_members must have shape (Nb, 2), got {bm.shape}")
            top.bond_members = bm
            top.bond_type_ids = np.full(bm.shape[0], -1, dtype=np.int32)
        else:
            top.bond_members = np.empty((0, 2), dtype=np.int32)
            top.bond_type_ids = np.empty((0,), dtype=np.int32)

        return top

    @classmethod
    def from_replicated_arrays(
        cls,
        templates: dict[str, Any] | Sequence[dict[str, Any]],
        counts: int | Sequence[int],
        *,
        positions: np.ndarray | None = None,
        box: Box | None = None,
        periodicity: tuple[bool, bool, bool] | None = None,
        name: str = "Topology",
    ) -> "SoATopology":
        """Stamp one or more arbitrary molecule templates into flat SoA arrays.

        Works for any bond graph topology (linear chains, branched/star/comb
        polymers, dendrimers, rings, multi-bead CG, or all-atom mixtures)
        without cloning per-atom Python objects.

        Parameters
        ----------
        templates : dict or sequence of dict
            One template array dictionary (such as from ``Compound.to_arrays()``)
            or a sequence of template dictionaries.
        counts : int or sequence of int
            Number of copies to instantiate for each template.
        positions : np.ndarray, optional
            Override ``(N_total, 3)`` positions array (nm). If omitted, template
            positions are tiled verbatim.
        box : gmso.Box, optional
            Simulation box.
        """
        if isinstance(templates, dict):
            template_list = [templates]
            count_list = [int(counts)]
        else:
            template_list = list(templates)
            count_list = [int(c) for c in counts]

        if len(template_list) != len(count_list):
            raise ValueError(
                f"templates ({len(template_list)}) and counts ({len(count_list)}) "
                "must have the same length"
            )

        # Build unified name table across all templates.
        name_table: list[str] = []
        name_to_id: dict[str, int] = {}
        remapped_name_ids: list[np.ndarray] = []
        for tmpl in template_list:
            t_names = tmpl["names"]
            t_remap = np.empty(len(t_names), dtype=np.uint16)
            for i, nm in enumerate(t_names):
                nid = name_to_id.get(nm)
                if nid is None:
                    nid = len(name_table)
                    name_to_id[nm] = nid
                    name_table.append(nm)
                t_remap[i] = nid
            remapped_name_ids.append(t_remap[np.asarray(tmpl["name_ids"], dtype=np.int32)])

        total_sites = sum(
            int(len(tmpl["name_ids"])) * c
            for tmpl, c in zip(template_list, count_list)
        )
        total_bonds = sum(
            int(len(tmpl["bonds"])) * c
            for tmpl, c in zip(template_list, count_list)
        )

        if positions is not None:
            pos_out = np.ascontiguousarray(positions, dtype=np.float64)
            if pos_out.shape != (total_sites, 3):
                raise ValueError(
                    f"positions must have shape ({total_sites}, 3), got {pos_out.shape}"
                )
        else:
            pos_out = np.empty((total_sites, 3), dtype=np.float64)

        name_ids_out = np.empty(total_sites, dtype=np.uint16)
        elements_out = np.empty(total_sites, dtype=np.uint8)
        masses_out = np.empty(total_sites, dtype=np.float32)
        charges_out = np.empty(total_sites, dtype=np.float32)
        bonds_out = np.empty((total_bonds, 2), dtype=np.int32)

        site_cursor = 0
        bond_cursor = 0
        for tmpl, t_nids, count in zip(template_list, remapped_name_ids, count_list):
            if count <= 0:
                continue
            n_t = int(len(t_nids))
            n_span = n_t * count
            s0, s1 = site_cursor, site_cursor + n_span

            if positions is None:
                pos_out[s0:s1] = np.tile(
                    np.asarray(tmpl["positions"], dtype=np.float64), (count, 1)
                )
            name_ids_out[s0:s1] = np.tile(t_nids, count)
            elements_out[s0:s1] = np.tile(
                np.asarray(tmpl["elements"], dtype=np.uint8), count
            )
            masses_out[s0:s1] = np.tile(
                np.asarray(tmpl["masses"], dtype=np.float32), count
            )
            charges_out[s0:s1] = np.tile(
                np.asarray(tmpl["charges"], dtype=np.float32), count
            )

            t_bonds = np.asarray(tmpl["bonds"], dtype=np.int32)
            nb_t = int(len(t_bonds))
            if nb_t > 0:
                offsets = (
                    site_cursor + np.arange(count, dtype=np.int32) * n_t
                )[:, None, None]
                stamped = (t_bonds[None, :, :] + offsets).reshape(nb_t * count, 2)
                bonds_out[bond_cursor : bond_cursor + nb_t * count] = stamped
                bond_cursor += nb_t * count

            site_cursor = s1

        return cls.from_arrays(
            positions=pos_out,
            bond_members=bonds_out,
            name_ids=name_ids_out,
            name_table=name_table,
            masses=masses_out,
            charges=charges_out,
            atomic_numbers=elements_out,
            box=box,
            periodicity=periodicity,
            name=name,
        )

    @classmethod
    def from_mbuild(
        cls,
        compound: Any,
        box: Any = None,
        search_method=element_by_symbol,
        parse_label: bool = True,
        infer_elements: bool = False,
    ) -> "SoATopology":
        """Extract an mbuild.Compound directly into columnar arrays without Pydantic objects."""
        import mbuild as mb
        from gmso.external.convert_mbuild import from_mbuild_box

        if not isinstance(compound, mb.Compound):
            raise TypeError("Argument compound is not an mbuild.Compound")
        if compound.parent is not None:
            raise ValueError("Compound must be a top-level compound with no parent")

        particles = list(compound.particles())
        n_sites = len(particles)

        positions = np.ascontiguousarray(compound.xyz, dtype=np.float64)
        masses = np.full(n_sites, np.nan, dtype=np.float32)
        charges = np.full(n_sites, np.nan, dtype=np.float32)
        atomic_numbers = np.zeros(n_sites, dtype=np.uint8)
        name_ids = np.empty(n_sites, dtype=np.uint16)

        name_table: list[str] = []
        name_to_id: dict[str, int] = {}
        elem_cache: dict[str, int] = {}
        particle_to_idx: dict[Any, int] = {}

        for idx, part in enumerate(particles):
            particle_to_idx[part] = idx

            pname = part.name if part.name else "Atom"
            nid = name_to_id.get(pname)
            if nid is None:
                nid = len(name_table)
                name_table.append(pname)
                name_to_id[pname] = nid
            name_ids[idx] = nid

            # Element extraction with symbol caching.
            p_el = part.element
            z = 0
            if p_el is not None:
                sym = p_el.symbol
                z = elem_cache.get(sym, -1)
                if z < 0:
                    el = search_method(sym)
                    z = int(el.atomic_number) if el is not None else 0
                    elem_cache[sym] = z
            elif infer_elements:
                z = elem_cache.get(pname, -1)
                if z < 0:
                    el = search_method(pname)
                    z = int(el.atomic_number) if el is not None else 0
                    elem_cache[pname] = z
            atomic_numbers[idx] = z

            p_mass = part.mass
            if p_mass:
                masses[idx] = np.float32(p_mass)
            elif z > 0:
                masses[idx] = _ELEMENT_MASS_BY_Z[z]

            p_charge = part.charge
            if p_charge:
                charges[idx] = np.float32(p_charge)

        # Bonds extracted directly to (Nb, 2) int32.
        bonds_raw = list(compound.bonds())
        n_bonds = len(bonds_raw)
        if n_bonds > 0:
            bond_members = np.empty((n_bonds, 2), dtype=np.int32)
            for idx, (b1, b2) in enumerate(bonds_raw):
                bond_members[idx, 0] = particle_to_idx[b1]
                bond_members[idx, 1] = particle_to_idx[b2]
        else:
            bond_members = np.empty((0, 2), dtype=np.int32)

        # Molecule and residue labels without per-site dicts.
        molecule_ids = np.full(n_sites, -1, dtype=np.int32)
        molecule_table: list[Molecule] = []
        residue_ids = np.full(n_sites, -1, dtype=np.int32)
        residue_table: list[Residue] = []

        if parse_label and n_sites > 0:
            bond_graph = compound.bond_graph
            bond_adj = bond_graph.adj
            mol_name_counts: dict[str, int] = {}
            res_tracker: dict[str, dict[Any, int]] = {}

            for comp in bond_graph.connected_components():
                if len(comp) == 1:
                    mol_tag = comp[0]
                else:
                    # Find lowest common ancestor across particles in the component.
                    ancestors = list(comp[0].ancestors())
                    anc_set = set(ancestors)
                    for part in comp[1:]:
                        part_anc = set(part.ancestors())
                        anc_set.intersection_update(part_anc)
                        if len(anc_set) == 1:
                            break
                    mol_tag = next(a for a in ancestors if a in anc_set)

                mname = mol_tag.name
                mnum = mol_name_counts.get(mname, -1) + 1
                mol_name_counts[mname] = mnum
                mol_id = len(molecule_table)
                molecule_table.append(Molecule(name=mname, number=mnum))

                for part in comp:
                    p_idx = particle_to_idx[part]
                    molecule_ids[p_idx] = mol_id

                    res_tag = (
                        part.parent
                        if (part.parent is not None and bond_adj[part])
                        else part
                    )
                    rname = res_tag.name
                    r_by_tag = res_tracker.get(rname)
                    if r_by_tag is None:
                        rid = len(residue_table)
                        residue_table.append(Residue(name=rname, number=0))
                        res_tracker[rname] = {res_tag: rid}
                    else:
                        rid = r_by_tag.get(res_tag)
                        if rid is None:
                            rid = len(residue_table)
                            residue_table.append(
                                Residue(name=rname, number=len(r_by_tag))
                            )
                            r_by_tag[res_tag] = rid
                    residue_ids[p_idx] = rid

        if box is not None:
            gmso_box = from_mbuild_box(box)
        elif compound.box is not None:
            gmso_box = from_mbuild_box(compound.box)
        else:
            gmso_box = from_mbuild_box(compound.get_boundingbox())

        return cls.from_arrays(
            positions=positions,
            bond_members=bond_members,
            name_ids=name_ids,
            name_table=name_table,
            masses=masses,
            charges=charges,
            atomic_numbers=atomic_numbers,
            molecule_ids=molecule_ids,
            molecule_table=molecule_table,
            residue_ids=residue_ids,
            residue_table=residue_table,
            box=gmso_box,
            periodicity=compound.periodicity,
        )

    # ------------------------------------------------------------------
    # Fast CSR operations: identify_connections and generate_pairs_lists
    # ------------------------------------------------------------------
    def identify_connections(self, index_only: bool = False):
        """Enumerate all angles, dihedrals, and impropers directly into int32 arrays."""
        lib = _load_kernels()
        if lib is None:
            angles, dihedrals, impropers = self._identify_connections_py()
        else:
            n_angles = ctypes.c_int64(0)
            n_dihedrals = ctypes.c_int64(0)
            n_impropers = ctypes.c_int64(0)

            handle = lib.build_csr_and_count(
                ctypes.c_int32(self.n_sites),
                ctypes.c_int32(self.n_bonds),
                _ptr_i32(self.bond_members),
                ctypes.byref(n_angles),
                ctypes.byref(n_dihedrals),
                ctypes.byref(n_impropers),
            )

            na = n_angles.value
            nd = n_dihedrals.value
            ni = n_impropers.value

            angles = np.empty((na, 3), dtype=np.int32)
            dihedrals = np.empty((nd, 4), dtype=np.int32)
            impropers = np.empty((ni, 4), dtype=np.int32)

            lib.fill_connections_and_free(
                handle,
                _ptr_i32(angles),
                _ptr_i32(dihedrals),
                _ptr_i32(impropers),
                ctypes.c_int64(nd),
            )

        na = int(angles.shape[0])
        nd = int(dihedrals.shape[0])
        ni = int(impropers.shape[0])

        if index_only:
            return {
                "angles": angles,
                "dihedrals": dihedrals,
                "impropers": impropers,
            }

        self.angle_members = angles
        self.angle_type_ids = np.full(na, -1, dtype=np.int32)

        self.dihedral_members = dihedrals
        self.dihedral_type_ids = np.full(nd, -1, dtype=np.int32)

        self.improper_members = impropers
        self.improper_type_ids = np.full(ni, -1, dtype=np.int32)
        return self

    def _identify_connections_py(
        self,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Pure-Python/NumPy fallback for identify_connections."""
        adj: list[list[int]] = [[] for _ in range(self.n_sites)]
        for u_i, v_i in self.bond_members.tolist():
            if u_i != v_i:
                adj[u_i].append(v_i)
                adj[v_i].append(u_i)
        for nbrs in adj:
            if len(nbrs) > 1:
                nbrs.sort()

        angles: list[tuple[int, int, int]] = []
        dihedrals: list[tuple[int, int, int, int]] = []
        impropers: list[tuple[int, int, int, int]] = []

        for j in range(self.n_sites):
            nbrs = adj[j]
            deg = len(nbrs)
            if deg >= 2:
                for a_idx in range(deg):
                    i = nbrs[a_idx]
                    for b_idx in range(a_idx + 1, deg):
                        k = nbrs[b_idx]
                        angles.append((i, j, k))
            if deg >= 3:
                for a_idx in range(deg):
                    n1 = nbrs[a_idx]
                    for b_idx in range(a_idx + 1, deg):
                        n2 = nbrs[b_idx]
                        for c_idx in range(b_idx + 1, deg):
                            n3 = nbrs[c_idx]
                            impropers.append((j, n1, n2, n3))

        for j in range(self.n_sites):
            nbrs_j = adj[j]
            if len(nbrs_j) < 2:
                continue
            for k in nbrs_j:
                if k <= j:
                    continue
                nbrs_k = adj[k]
                if len(nbrs_k) < 2:
                    continue
                for i in nbrs_j:
                    if i == k:
                        continue
                    for l_i in nbrs_k:
                        if l_i == j or l_i == i:
                            continue
                        dihedrals.append((i, j, k, l_i))

        angles_arr = (
            np.asarray(angles, dtype=np.int32)
            if angles
            else np.empty((0, 3), dtype=np.int32)
        )
        dihedrals_arr = (
            np.asarray(dihedrals, dtype=np.int32)
            if dihedrals
            else np.empty((0, 4), dtype=np.int32)
        )
        impropers_arr = (
            np.asarray(impropers, dtype=np.int32)
            if impropers
            else np.empty((0, 4), dtype=np.int32)
        )
        return angles_arr, dihedrals_arr, impropers_arr

    def generate_pairs_lists(
        self,
        refer_from_scaling_factor: bool = False,
        return_indices: bool = True,
    ) -> dict[str, Any]:
        """Generate 1-2, 1-3, and 1-4 pair arrays directly from integer topology arrays."""
        nb_scalings, coul_scalings = self.scaling_factors
        if refer_from_scaling_factor:
            want_12 = int(bool(nb_scalings[0] or coul_scalings[0]))
            want_13 = int(bool(nb_scalings[1] or coul_scalings[1]))
            want_14 = int(bool(nb_scalings[2] or coul_scalings[2]))
        else:
            want_12 = 1
            want_13 = 1
            want_14 = 1

        lib = _load_kernels()
        if lib is None:
            p12, p13, p14 = self._generate_pairs_py(want_12, want_13, want_14)
        else:
            n12 = ctypes.c_int64(0)
            n13 = ctypes.c_int64(0)
            n14 = ctypes.c_int64(0)

            handle = lib.compute_pairs_csr(
                ctypes.c_int32(self.n_sites),
                ctypes.c_int32(self.n_bonds),
                _ptr_i32(self.bond_members),
                ctypes.c_int64(self.n_angles),
                _ptr_i32(self.angle_members),
                ctypes.c_int64(self.n_dihedrals),
                _ptr_i32(self.dihedral_members),
                ctypes.c_int32(want_12),
                ctypes.c_int32(want_13),
                ctypes.c_int32(want_14),
                ctypes.byref(n12),
                ctypes.byref(n13),
                ctypes.byref(n14),
            )

            p12 = np.empty((n12.value, 2), dtype=np.int32) if want_12 else None
            p13 = np.empty((n13.value, 2), dtype=np.int32) if want_13 else None
            p14 = np.empty((n14.value, 2), dtype=np.int32) if want_14 else None

            lib.unpack_pairs_and_free(
                handle,
                _ptr_i32(p12),
                _ptr_i32(p13),
                _ptr_i32(p14),
            )

        result: dict[str, Any] = {}
        for key, arr in (("pairs12", p12), ("pairs13", p13), ("pairs14", p14)):
            if arr is not None:
                if return_indices:
                    result[key] = arr
                else:
                    result[key] = [
                        [SiteProxy(self, int(u_i)), SiteProxy(self, int(v_i))]
                        for u_i, v_i in arr
                    ]
        return result

    def _generate_pairs_py(
        self, want_12: int, want_13: int, want_14: int
    ) -> tuple[np.ndarray | None, np.ndarray | None, np.ndarray | None]:
        """Pure-Python/NumPy fallback for generate_pairs_lists."""
        if not (want_12 or want_13 or want_14):
            return None, None, None

        bond_set: set[tuple[int, int]] = set()
        for u_i, v_i in self.bond_members.tolist():
            a, b = (u_i, v_i) if u_i < v_i else (v_i, u_i)
            bond_set.add((a, b))

        p12 = (
            np.asarray(sorted(bond_set), dtype=np.int32)
            if want_12 and bond_set
            else (np.empty((0, 2), dtype=np.int32) if want_12 else None)
        )

        p13_set: set[tuple[int, int]] = set()
        if want_13 or want_14:
            for i, _j, k in self.angle_members.tolist():
                a, b = (i, k) if i < k else (k, i)
                if (a, b) not in bond_set:
                    p13_set.add((a, b))

        p13 = (
            np.asarray(sorted(p13_set), dtype=np.int32)
            if want_13 and p13_set
            else (np.empty((0, 2), dtype=np.int32) if want_13 else None)
        )

        p14_set: set[tuple[int, int]] = set()
        if want_14:
            for i, _j, _k, l_i in self.dihedral_members.tolist():
                a, b = (i, l_i) if i < l_i else (l_i, i)
                if (a, b) not in bond_set and (a, b) not in p13_set:
                    p14_set.add((a, b))

        p14 = (
            np.asarray(sorted(p14_set), dtype=np.int32)
            if want_14 and p14_set
            else (np.empty((0, 2), dtype=np.int32) if want_14 else None)
        )
        return p12, p13, p14

    # ------------------------------------------------------------------
    # Direct GSD Frame export
    # ------------------------------------------------------------------
    def _build_site_key_ranks(self, prefer_atomclass: bool, lex_sort: bool = False):
        """Return (site_key_ids: int32[N], key_labels: list[str]) ordered by sort key."""
        all_typed = bool(self.n_sites > 0 and np.all(self.atom_type_ids >= 0))
        if all_typed:
            if prefer_atomclass and all(
                getattr(at, "atomclass", "") != "" for at in self.atom_type_table
            ):
                raw_labels = [at.atomclass for at in self.atom_type_table]
            else:
                raw_labels = [at.name for at in self.atom_type_table]
            src_ids = self.atom_type_ids
        else:
            raw_labels = self.name_table
            src_ids = self.name_ids

        if lex_sort:
            unique_sorted = sorted(set(raw_labels))
        else:
            unique_sorted = sorted(set(raw_labels), key=_natural_sort_key)

        label_to_rank = {lbl: idx for idx, lbl in enumerate(unique_sorted)}
        remap = np.array(
            [label_to_rank[lbl] for lbl in raw_labels], dtype=np.int32
        )
        site_key_ids = np.ascontiguousarray(remap[src_ids], dtype=np.int32)
        return site_key_ids, unique_sorted

    def _orient_and_type(
        self,
        kind_code: int,
        members: np.ndarray,
        site_key_ids: np.ndarray,
        key_labels: list[str],
    ) -> tuple[np.ndarray, np.ndarray, list[str]]:
        lib = _load_kernels()
        n_conn, width = members.shape
        if lib is None:
            return self._orient_and_type_py(
                kind_code, members, site_key_ids, key_labels
            )
        out_groups = np.empty((n_conn, width), dtype=np.int32)
        out_typeids = np.empty((n_conn,), dtype=np.int32)
        n_unique = ctypes.c_int64(0)

        handle = lib.orient_and_type_connections(
            ctypes.c_int32(kind_code),
            ctypes.c_int64(n_conn),
            _ptr_i32(members),
            _ptr_i32(site_key_ids),
            _ptr_i32(out_groups),
            _ptr_i32(out_typeids),
            ctypes.byref(n_unique),
        )

        nu = n_unique.value
        unique_keys = np.empty((nu,), dtype=np.uint64)
        lib.unpack_type_table_and_free(handle, _ptr_u64(unique_keys))

        return out_groups, out_typeids, self._format_packed_types(
            unique_keys, width, key_labels
        )

    def _orient_and_type_py(
        self,
        kind_code: int,
        members: np.ndarray,
        site_key_ids: np.ndarray,
        key_labels: list[str],
    ) -> tuple[np.ndarray, np.ndarray, list[str]]:
        """Vectorized pure-NumPy fallback for _orient_and_type."""
        n_conn, width = members.shape
        out_groups = np.array(members, dtype=np.int32, copy=True)
        keys = site_key_ids[out_groups].astype(np.uint64)

        if kind_code == 0:  # Bond or pair: flip if k0 > k1
            flip = keys[:, 0] > keys[:, 1]
            out_groups[flip] = out_groups[flip, ::-1]
            keys[flip] = keys[flip, ::-1]
            packed = (keys[:, 0] << np.uint64(16)) | keys[:, 1]
        elif kind_code == 1:  # Angle: flip if k0 > k2
            flip = keys[:, 0] > keys[:, 2]
            out_groups[flip] = out_groups[flip, ::-1]
            keys[flip] = keys[flip, ::-1]
            packed = (
                (keys[:, 0] << np.uint64(32))
                | (keys[:, 1] << np.uint64(16))
                | keys[:, 2]
            )
        elif kind_code == 2:  # Dihedral: flip if (k0, k1) > (k3, k2)
            fwd = (keys[:, 0] << np.uint64(16)) | keys[:, 1]
            rev = (keys[:, 3] << np.uint64(16)) | keys[:, 2]
            flip = fwd > rev
            out_groups[flip] = out_groups[flip, ::-1]
            keys[flip] = keys[flip, ::-1]
            packed = (
                (keys[:, 0] << np.uint64(48))
                | (keys[:, 1] << np.uint64(32))
                | (keys[:, 2] << np.uint64(16))
                | keys[:, 3]
            )
        else:  # Improper: sort outer 3 neighbors by key
            outer_k = keys[:, 1:4]
            order = np.argsort(outer_k, axis=1, kind="stable")
            rows = np.arange(n_conn)[:, None]
            out_groups[:, 1:4] = out_groups[:, 1:4][rows, order]
            keys[:, 1:4] = outer_k[rows, order]
            packed = (
                (keys[:, 0] << np.uint64(48))
                | (keys[:, 1] << np.uint64(32))
                | (keys[:, 2] << np.uint64(16))
                | keys[:, 3]
            )

        unique_keys, inverse = np.unique(packed, return_inverse=True)
        out_typeids = np.ascontiguousarray(inverse, dtype=np.int32)
        return out_groups, out_typeids, self._format_packed_types(
            unique_keys, width, key_labels
        )

    @staticmethod
    def _format_packed_types(
        unique_keys: np.ndarray, width: int, key_labels: list[str]
    ) -> list[str]:
        """Format only the small table of unique type strings."""
        type_names: list[str] = []
        if width == 2:
            for packed in unique_keys:
                p = int(packed)
                k0 = (p >> 16) & 0xFFFF
                k1 = p & 0xFFFF
                type_names.append(f"{key_labels[k0]}-{key_labels[k1]}")
        elif width == 3:
            for packed in unique_keys:
                p = int(packed)
                k0 = (p >> 32) & 0xFFFF
                k1 = (p >> 16) & 0xFFFF
                k2 = p & 0xFFFF
                type_names.append(
                    f"{key_labels[k0]}-{key_labels[k1]}-{key_labels[k2]}"
                )
        else:
            for packed in unique_keys:
                p = int(packed)
                k0 = (p >> 48) & 0xFFFF
                k1 = (p >> 32) & 0xFFFF
                k2 = (p >> 16) & 0xFFFF
                k3 = p & 0xFFFF
                type_names.append(
                    f"{key_labels[k0]}-{key_labels[k1]}-{key_labels[k2]}-{key_labels[k3]}"
                )
        return type_names

    def to_gsd_snapshot(
        self,
        base_units: dict[str, Any] | None = None,
        shift_coords: bool = True,
        parse_special_pairs: bool = True,
    ) -> tuple[gsd.hoomd.Frame, dict[str, Any]]:
        """Export this SoATopology directly to a gsd.hoomd.Frame."""
        default_units = {
            "length": u.unyt_quantity(1, "nm"),
            "energy": u.unyt_quantity(1, "kJ/mol"),
            "mass": u.unyt_quantity(1, "amu"),
            "angle": u.unyt_quantity(1, "rad"),
            "dimensionless": u.unyt_quantity(1, "dimensionless"),
        }
        if not base_units:
            base_units = default_units
        else:
            merged = dict(default_units)
            merged.update(base_units)
            base_units = merged

        length_unit = base_units["length"]
        mass_unit = base_units["mass"]
        energy_unit = base_units["energy"]

        snap = gsd.hoomd.Frame()
        snap.configuration.step = 0
        snap.configuration.dimensions = 3

        # Box information.
        if self.box is not None:
            if np.allclose(
                self.box.angles.to_value(u.degree), [90.0, 90.0, 90.0], rtol=1e-5, atol=1e-8
            ):
                lx, ly, lz = self.box.lengths.to_value(length_unit)
                xy, xz, yz = 0.0, 0.0, 0.0
            else:
                u_vecs = self.box.get_unit_vectors()
                lx, ly, lz = self.box.lengths.to_value(length_unit)
                xy = float(u_vecs[1][0])
                xz = float(u_vecs[2][0])
                yz = float(u_vecs[2][1])
        else:
            mins = self.positions.min(axis=0)
            maxs = self.positions.max(axis=0)
            scale = float((1.0 * self.positions_unit).to_value(length_unit))
            lx, ly, lz = (maxs - mins) * scale
            xy, xz, yz = 0.0, 0.0, 0.0

        snap.configuration.box = np.array([lx, ly, lz, xy, xz, yz], dtype=np.float64)

        # Particle positions, masses, charges, and types directly from arrays.
        pos_scale = float((1.0 * self.positions_unit).to_value(length_unit))
        xyz = self.positions * pos_scale if pos_scale != 1.0 else self.positions.copy()
        if shift_coords:
            xyz = coord_shift(xyz, u.unyt_array([lx, ly, lz]))

        mass_scale = float((1.0 * self.mass_unit).to_value(mass_unit))
        masses = np.where(np.isnan(self.masses), 0.0, self.masses).astype(np.float64)
        if mass_scale != 1.0:
            masses *= mass_scale

        e0 = u.physical_constants.eps_0.in_units(
            u.elementary_charge**2 / (energy_unit * length_unit)
        )
        charge_factor = float(
            ((4.0 * np.pi * e0 * length_unit * energy_unit) ** 0.5).to_value(
                u.elementary_charge
            )
        )
        charges = np.where(np.isnan(self.charges), 0.0, self.charges).astype(np.float64)
        charges /= charge_factor

        # Particle types: atom_type.name if typed else site.name, sorted lexicographically.
        all_typed = bool(self.n_sites > 0 and np.all(self.atom_type_ids >= 0))
        if all_typed:
            raw_ptypes = [at.name for at in self.atom_type_table]
            src_pids = self.atom_type_ids
        else:
            raw_ptypes = self.name_table
            src_pids = self.name_ids

        unique_ptypes = sorted(set(raw_ptypes))
        ptype_to_id = {t: i for i, t in enumerate(unique_ptypes)}
        remap = np.array([ptype_to_id[t] for t in raw_ptypes], dtype=np.int32)
        typeids = np.ascontiguousarray(remap[src_pids], dtype=np.int32)

        snap.particles.N = self.n_sites
        snap.particles.types = unique_ptypes
        snap.particles.position = xyz
        snap.particles.typeid = typeids
        snap.particles.mass = masses
        snap.particles.charge = charges
        snap.particles.orientation = np.tile(
            np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64), (self.n_sites, 1)
        )

        # Special pairs (1-2 / 1-3 / 1-4 according to scaling_factors).
        if parse_special_pairs:
            pairs_dict = self.generate_pairs_lists(
                refer_from_scaling_factor=True, return_indices=True
            )
            non_empty = [arr for arr in pairs_dict.values() if arr.shape[0] > 0]
            if non_empty:
                all_pairs = (
                    non_empty[0]
                    if len(non_empty) == 1
                    else np.ascontiguousarray(np.vstack(non_empty), dtype=np.int32)
                )
                pair_keys, pair_labels = self._build_site_key_ranks(
                    prefer_atomclass=False, lex_sort=True
                )
                pgroups, ptypeids, ptypes = self._orient_and_type(
                    0, all_pairs, pair_keys, pair_labels
                )
                snap.pairs.N = int(pgroups.shape[0])
                snap.pairs.group = pgroups
                snap.pairs.types = ptypes
                snap.pairs.typeid = ptypeids
            else:
                snap.pairs.N = 0
                snap.pairs.group = np.empty((0, 2), dtype=np.int32)
                snap.pairs.types = []
                snap.pairs.typeid = np.empty((0,), dtype=np.int32)

        # Bonds, angles, dihedrals, impropers.
        if (
            self.n_bonds > 0
            or self.n_angles > 0
            or self.n_dihedrals > 0
            or self.n_impropers > 0
        ):
            conn_keys, conn_labels = self._build_site_key_ranks(
                prefer_atomclass=True, lex_sort=False
            )

        if self.n_bonds > 0:
            bgroups, btypeids, btypes = self._orient_and_type(
                0, self.bond_members, conn_keys, conn_labels
            )
            snap.bonds.N = self.n_bonds
            snap.bonds.types = btypes
            snap.bonds.typeid = btypeids
            snap.bonds.group = bgroups

        if self.n_angles > 0:
            agroups, atypeids, atypes = self._orient_and_type(
                1, self.angle_members, conn_keys, conn_labels
            )
            snap.angles.N = self.n_angles
            snap.angles.types = atypes
            snap.angles.typeid = atypeids
            snap.angles.group = agroups

        if self.n_dihedrals > 0:
            dgroups, dtypeids, dtypes = self._orient_and_type(
                2, self.dihedral_members, conn_keys, conn_labels
            )
            snap.dihedrals.N = self.n_dihedrals
            snap.dihedrals.types = dtypes
            snap.dihedrals.typeid = dtypeids
            snap.dihedrals.group = dgroups

        if self.n_impropers > 0:
            igroups, itypeids, itypes = self._orient_and_type(
                3, self.improper_members, conn_keys, conn_labels
            )
            snap.impropers.N = self.n_impropers
            snap.impropers.types = itypes
            snap.impropers.typeid = itypeids
            snap.impropers.group = igroups

        return snap, base_units
