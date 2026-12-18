"""Flat NumPy array backing store for gmso.Topology.

Instead of storing one Pydantic ``Atom`` object per site and one ``Bond``,
``Angle``, ``Dihedral``, or ``Improper`` object per connection,
``ArrayTopologyStore`` stores one contiguous NumPy array per attribute
(positions, masses, charges, atomic numbers, and integer member-index arrays)
alongside one ``unyt`` unit per physical quantity and small lookup tables for
strings and force-field parameter objects.
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np
import unyt as u
from boltons.setutils import IndexedSet

from gmso.abc.abstract_site import Molecule, Residue
from gmso.core._array_topology.connections import generate_pairs, identify_connections
from gmso.core._array_topology.hoomd import store_to_gsd_snapshot
from gmso.core._array_topology.proxies import (
    ELEMENT_BY_Z,
    ELEMENT_MASS_BY_Z,
    ConnectionView,
    SiteProxy,
    SiteView,
)
from gmso.core.angle import Angle
from gmso.core.atom import Atom
from gmso.core.bond import Bond
from gmso.core.box import Box
from gmso.core.dihedral import Dihedral
from gmso.core.improper import Improper


def _load_optional_table(
    n_sites: int,
    ids: np.ndarray | None,
    table: list[Any] | None,
    *,
    by_identity: bool = False,
) -> tuple[np.ndarray, list[Any], dict[Any, int]]:
    """Build an int32 ID array, lookup table, and reverse index map."""
    if ids is None:
        return np.full(n_sites, -1, dtype=np.int32), [], {}
    arr = np.ascontiguousarray(ids, dtype=np.int32)
    items = list(table) if table is not None else []
    mapping = {
        (id(item) if by_identity else item): i for i, item in enumerate(items)
    }
    return arr, items, mapping


def _stamp_template_slice(
    tmpl: dict[str, Any],
    remapped_name_ids: np.ndarray,
    count: int,
    site_cursor: int,
    bond_cursor: int,
    *,
    pos_out: np.ndarray | None,
    name_ids_out: np.ndarray,
    elements_out: np.ndarray,
    masses_out: np.ndarray,
    charges_out: np.ndarray,
    bonds_out: np.ndarray,
) -> tuple[int, int]:
    """Copy ``count`` instances of one template into preallocated output arrays."""
    n_t = int(len(remapped_name_ids))
    s0, s1 = site_cursor, site_cursor + n_t * count

    if pos_out is not None:
        pos_out[s0:s1] = np.tile(
            np.asarray(tmpl["positions"], dtype=np.float64), (count, 1)
        )
    name_ids_out[s0:s1] = np.tile(remapped_name_ids, count)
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
        offsets = (site_cursor + np.arange(count, dtype=np.int32) * n_t)[
            :, None, None
        ]
        stamped = (t_bonds[None, :, :] + offsets).reshape(nb_t * count, 2)
        bonds_out[bond_cursor : bond_cursor + nb_t * count] = stamped
        bond_cursor += nb_t * count

    return s1, bond_cursor


def _merge_template_names(
    template_list: list[dict[str, Any]],
) -> tuple[list[str], list[np.ndarray]]:
    """Merge per-template name tables into one shared table and remap each template."""
    name_table: list[str] = []
    name_to_id: dict[str, int] = {}
    remapped_ids: list[np.ndarray] = []

    for tmpl in template_list:
        t_names = tmpl["names"]
        remap = np.empty(len(t_names), dtype=np.uint16)
        for i, name in enumerate(t_names):
            nid = name_to_id.get(name)
            if nid is None:
                nid = len(name_table)
                name_to_id[name] = nid
                name_table.append(name)
            remap[i] = nid
        remapped_ids.append(remap[np.asarray(tmpl["name_ids"], dtype=np.int32)])

    return name_table, remapped_ids


class ArrayTopologyStore:
    """Flat NumPy array storage attached to a ``gmso.Topology``.

    Table layout for ``N`` sites:
      - ``positions``: ``float64[N, 3]`` in ``positions_unit`` (default ``nm``)
      - ``masses``: ``float32[N]`` in ``mass_unit`` (default ``amu``; ``NaN`` = unset)
      - ``charges``: ``float32[N]`` in ``charge_unit`` (default ``e``; ``NaN`` = unset)
      - ``atomic_numbers``: ``uint8[N]`` (``0`` = unset)
      - ``name_ids``: ``uint16[N]`` indexing ``name_table``
      - ``atom_type_ids``: ``int32[N]`` indexing ``atom_type_table`` (``-1`` = unset)
      - ``molecule_ids``: ``int32[N]`` indexing ``molecule_table`` (``-1`` = unset)
      - ``residue_ids``: ``int32[N]`` indexing ``residue_table`` (``-1`` = unset)

    Connections are stored as ``int32`` index tables (``bond_members[Nb, 2]``,
    ``angle_members[Na, 3]``, ``dihedral_members[Nd, 4]``, ``improper_members[Ni, 4]``)
    paired with ``int32`` type-ID arrays and small type lookup tables.
    """

    def __init__(self) -> None:
        self.positions_unit = u.nm
        self.mass_unit = u.amu
        self.charge_unit = u.elementary_charge

        self.positions = np.empty((0, 3), dtype=np.float64)
        self.masses = np.empty((0,), dtype=np.float32)
        self.charges = np.empty((0,), dtype=np.float32)
        self.atomic_numbers = np.empty((0,), dtype=np.uint8)
        self.name_ids = np.empty((0,), dtype=np.uint16)
        self.atom_type_ids = np.empty((0,), dtype=np.int32)
        self.molecule_ids = np.empty((0,), dtype=np.int32)
        self.residue_ids = np.empty((0,), dtype=np.int32)

        self.name_table: list[str] = []
        self._name_to_id: dict[str, int] = {}

        self.atom_type_table: list[Any] = []
        self._atom_type_to_id: dict[int, int] = {}

        self.molecule_table: list[Molecule] = []
        self._molecule_to_id: dict[Molecule, int] = {}

        self.residue_table: list[Residue] = []
        self._residue_to_id: dict[Residue, int] = {}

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

        self.sites_view = SiteView(self)
        self.bonds_view = ConnectionView(self, "bond")
        self.angles_view = ConnectionView(self, "angle")
        self.dihedrals_view = ConnectionView(self, "dihedral")
        self.impropers_view = ConnectionView(self, "improper")

    # ------------------------------------------------------------------
    # Lookup-table interning helpers
    # ------------------------------------------------------------------
    def intern_name(self, name: str) -> int:
        nid = self._name_to_id.get(name)
        if nid is None:
            nid = len(self.name_table)
            self.name_table.append(name)
            self._name_to_id[name] = nid
        return nid

    def intern_atom_type(self, atom_type: Any) -> int:
        key = id(atom_type)
        tid = self._atom_type_to_id.get(key)
        if tid is None:
            tid = len(self.atom_type_table)
            self.atom_type_table.append(atom_type)
            self._atom_type_to_id[key] = tid
        return tid

    def intern_molecule(self, molecule: Molecule) -> int:
        mid = self._molecule_to_id.get(molecule)
        if mid is None:
            mid = len(self.molecule_table)
            self.molecule_table.append(molecule)
            self._molecule_to_id[molecule] = mid
        return mid

    def intern_residue(self, residue: Residue) -> int:
        rid = self._residue_to_id.get(residue)
        if rid is None:
            rid = len(self.residue_table)
            self.residue_table.append(residue)
            self._residue_to_id[residue] = rid
        return rid

    def get_member_array(self, kind: str) -> np.ndarray:
        if kind == "bond":
            return self.bond_members
        if kind == "angle":
            return self.angle_members
        if kind == "dihedral":
            return self.dihedral_members
        if kind == "improper":
            return self.improper_members
        raise ValueError(f"Unknown connection kind: {kind}")

    def get_type_store(self, kind: str) -> tuple[np.ndarray, list[Any]]:
        if kind == "bond":
            return self.bond_type_ids, self.bond_type_table
        if kind == "angle":
            return self.angle_type_ids, self.angle_type_table
        if kind == "dihedral":
            return self.dihedral_type_ids, self.dihedral_type_table
        if kind == "improper":
            return self.improper_type_ids, self.improper_type_table
        raise ValueError(f"Unknown connection kind: {kind}")

    def intern_connection_type(self, kind: str, conn_type: Any) -> int:
        tables = {
            "bond": (self.bond_type_table, self._bond_type_to_id),
            "angle": (self.angle_type_table, self._angle_type_to_id),
            "dihedral": (self.dihedral_type_table, self._dihedral_type_to_id),
            "improper": (self.improper_type_table, self._improper_type_to_id),
        }
        if kind not in tables:
            raise ValueError(f"Unknown connection kind: {kind}")
        table, mapping = tables[kind]
        key = id(conn_type)
        tid = mapping.get(key)
        if tid is None:
            tid = len(table)
            table.append(conn_type)
            mapping[key] = tid
        return tid

    # ------------------------------------------------------------------
    # Counts and memory accounting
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
    def _site_nbytes(self) -> int:
        return (
            self.positions.nbytes
            + self.masses.nbytes
            + self.charges.nbytes
            + self.atomic_numbers.nbytes
            + self.name_ids.nbytes
            + self.atom_type_ids.nbytes
            + self.molecule_ids.nbytes
            + self.residue_ids.nbytes
        )

    @property
    def nbytes(self) -> int:
        return (
            self._site_nbytes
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
        site_bytes = self._site_nbytes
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
    # Bulk constructors
    # ------------------------------------------------------------------
    def _set_names(
        self,
        n_sites: int,
        names: Sequence[str] | None,
        name_ids: np.ndarray | None,
        name_table: list[str] | None,
    ) -> None:
        if name_ids is not None and name_table is not None:
            self.name_ids = np.ascontiguousarray(name_ids, dtype=np.uint16)
            self.name_table = list(name_table)
            self._name_to_id = {s: i for i, s in enumerate(self.name_table)}
        elif names is not None:
            ids = np.empty(n_sites, dtype=np.uint16)
            for i, s in enumerate(names):
                ids[i] = self.intern_name(s)
            self.name_ids = ids
        else:
            self.intern_name("Atom")
            self.name_ids = np.zeros(n_sites, dtype=np.uint16)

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
    ) -> ArrayTopologyStore:
        """Build an ArrayTopologyStore directly from flat NumPy arrays."""
        store = cls()
        pos = np.ascontiguousarray(positions, dtype=np.float64)
        if pos.ndim != 2 or pos.shape[1] != 3:
            raise ValueError(f"positions must have shape (N, 3), got {pos.shape}")
        n_sites = pos.shape[0]
        store.positions = pos

        store.atomic_numbers = (
            np.ascontiguousarray(atomic_numbers, dtype=np.uint8)
            if atomic_numbers is not None
            else np.zeros(n_sites, dtype=np.uint8)
        )
        store.masses = (
            np.ascontiguousarray(masses, dtype=np.float32)
            if masses is not None
            else ELEMENT_MASS_BY_Z[store.atomic_numbers].copy()
        )
        store.charges = (
            np.ascontiguousarray(charges, dtype=np.float32)
            if charges is not None
            else np.full(n_sites, np.nan, dtype=np.float32)
        )
        store._set_names(n_sites, names, name_ids, name_table)

        (
            store.atom_type_ids,
            store.atom_type_table,
            store._atom_type_to_id,
        ) = _load_optional_table(
            n_sites, atom_type_ids, atom_type_table, by_identity=True
        )
        (
            store.molecule_ids,
            store.molecule_table,
            store._molecule_to_id,
        ) = _load_optional_table(n_sites, molecule_ids, molecule_table)
        (
            store.residue_ids,
            store.residue_table,
            store._residue_to_id,
        ) = _load_optional_table(n_sites, residue_ids, residue_table)

        if bond_members is not None and len(bond_members) > 0:
            bm = np.ascontiguousarray(bond_members, dtype=np.int32)
            if bm.ndim != 2 or bm.shape[1] != 2:
                raise ValueError(
                    f"bond_members must have shape (Nb, 2), got {bm.shape}"
                )
            store.bond_members = bm
            store.bond_type_ids = np.full(bm.shape[0], -1, dtype=np.int32)

        return store

    @classmethod
    def from_replicated_arrays(
        cls,
        templates: dict[str, Any] | Sequence[dict[str, Any]],
        counts: int | Sequence[int],
        *,
        positions: np.ndarray | None = None,
    ) -> ArrayTopologyStore:
        """Stamp one or more molecule template dicts into flat NumPy arrays."""
        template_list = [templates] if isinstance(templates, dict) else list(templates)
        count_list = [int(counts)] if isinstance(templates, dict) else [int(c) for c in counts]
        if len(template_list) != len(count_list):
            raise ValueError(
                f"templates ({len(template_list)}) and counts ({len(count_list)}) "
                "must have the same length"
            )

        name_table, remapped_name_ids = _merge_template_names(template_list)
        total_sites = sum(
            int(len(tmpl["name_ids"])) * c
            for tmpl, c in zip(template_list, count_list)
        )
        total_bonds = sum(
            int(len(tmpl["bonds"])) * c for tmpl, c in zip(template_list, count_list)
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
            site_cursor, bond_cursor = _stamp_template_slice(
                tmpl,
                t_nids,
                count,
                site_cursor,
                bond_cursor,
                pos_out=pos_out if positions is None else None,
                name_ids_out=name_ids_out,
                elements_out=elements_out,
                masses_out=masses_out,
                charges_out=charges_out,
                bonds_out=bonds_out,
            )

        return cls.from_arrays(
            positions=pos_out,
            bond_members=bonds_out,
            name_ids=name_ids_out,
            name_table=name_table,
            masses=masses_out,
            charges=charges_out,
            atomic_numbers=elements_out,
        )

    # ------------------------------------------------------------------
    # Materialization to standard GMSO objects on structural mutation
    # ------------------------------------------------------------------
    def _build_atoms(self) -> list[Atom]:
        atoms: list[Atom] = []
        for idx in range(self.n_sites):
            z = int(self.atomic_numbers[idx])
            el = ELEMENT_BY_Z[z] if (0 < z < len(ELEMENT_BY_Z)) else None

            m_val = float(self.masses[idx])
            mass = (
                (el.mass if el is not None else None)
                if np.isnan(m_val)
                else u.unyt_quantity(m_val, self.mass_unit)
            )
            c_val = float(self.charges[idx])
            charge = (
                None if np.isnan(c_val) else u.unyt_quantity(c_val, self.charge_unit)
            )

            tid = int(self.atom_type_ids[idx])
            mid = int(self.molecule_ids[idx])
            rid = int(self.residue_ids[idx])

            atoms.append(
                Atom.model_construct(
                    name_=self.name_table[int(self.name_ids[idx])],
                    label_="",
                    group_=None,
                    molecule_=self.molecule_table[mid] if mid >= 0 else None,
                    residue_=self.residue_table[rid] if rid >= 0 else None,
                    position_=self.positions[idx].copy() * self.positions_unit,
                    charge_=charge,
                    mass_=mass,
                    element_=el,
                    atom_type_=self.atom_type_table[tid] if tid >= 0 else None,
                    restraint_=None,
                )
            )
        return atoms

    @staticmethod
    def _build_connections(
        sites: list[Atom],
        members: np.ndarray,
        type_ids: np.ndarray,
        type_table: list[Any],
        conn_cls: type,
        type_kwarg: str,
        unique_connections: dict[Any, Any],
    ) -> IndexedSet:
        conns = []
        for idx in range(members.shape[0]):
            conn_members = tuple(sites[int(x)] for x in members[idx])
            tid = int(type_ids[idx])
            ctype = type_table[tid] if tid >= 0 else None
            conn = conn_cls(connection_members=conn_members, **{type_kwarg: ctype})
            unique_connections[conn.equivalent_members()] = conn
            conns.append(conn)
        return IndexedSet(conns)

    def to_object_collections(self):
        """Convert flat arrays into standard GMSO IndexedSets of Atom and Connection objects."""
        sites = self._build_atoms()
        unique_connections: dict[Any, Any] = {}
        bonds = self._build_connections(
            sites,
            self.bond_members,
            self.bond_type_ids,
            self.bond_type_table,
            Bond,
            "bond_type",
            unique_connections,
        )
        angles = self._build_connections(
            sites,
            self.angle_members,
            self.angle_type_ids,
            self.angle_type_table,
            Angle,
            "angle_type",
            unique_connections,
        )
        dihedrals = self._build_connections(
            sites,
            self.dihedral_members,
            self.dihedral_type_ids,
            self.dihedral_type_table,
            Dihedral,
            "dihedral_type",
            unique_connections,
        )
        impropers = self._build_connections(
            sites,
            self.improper_members,
            self.improper_type_ids,
            self.improper_type_table,
            Improper,
            "improper_type",
            unique_connections,
        )
        return (
            IndexedSet(sites),
            bonds,
            angles,
            dihedrals,
            impropers,
            unique_connections,
        )

    # ------------------------------------------------------------------
    # Delegation to vectorized connection and HOOMD export modules
    # ------------------------------------------------------------------
    def identify_connections(self, index_only: bool = False):
        """Enumerate all angles, dihedrals, and impropers into int32 arrays."""
        angles, dihedrals, impropers = identify_connections(
            self.n_sites, self.bond_members
        )
        if index_only:
            return {
                "angles": angles,
                "dihedrals": dihedrals,
                "impropers": impropers,
            }

        self.angle_members = angles
        self.angle_type_ids = np.full(angles.shape[0], -1, dtype=np.int32)
        self.dihedral_members = dihedrals
        self.dihedral_type_ids = np.full(dihedrals.shape[0], -1, dtype=np.int32)
        self.improper_members = impropers
        self.improper_type_ids = np.full(impropers.shape[0], -1, dtype=np.int32)
        return None

    def generate_pairs_lists(
        self,
        scaling_factors: np.ndarray,
        refer_from_scaling_factor: bool = False,
        return_indices: bool = False,
    ) -> dict[str, Any]:
        """Generate 1-2, 1-3, and 1-4 pair lists directly from integer arrays."""
        pairs = generate_pairs(
            bond_members=self.bond_members,
            angle_members=self.angle_members,
            dihedral_members=self.dihedral_members,
            scaling_factors=scaling_factors,
            refer_from_scaling_factor=refer_from_scaling_factor,
        )
        if return_indices:
            return pairs
        return {
            key: [
                [SiteProxy(self, int(u_i)), SiteProxy(self, int(v_i))]
                for u_i, v_i in arr
            ]
            for key, arr in pairs.items()
        }

    def to_gsd_snapshot(
        self,
        box: Box | None,
        scaling_factors: np.ndarray,
        base_units: dict[str, Any] | str | None = None,
        shift_coords: bool = True,
        parse_special_pairs: bool = True,
    ):
        """Export flat arrays directly to a ``gsd.hoomd.Frame``."""
        return store_to_gsd_snapshot(
            self,
            box=box,
            scaling_factors=scaling_factors,
            base_units=base_units,
            shift_coords=shift_coords,
            parse_special_pairs=parse_special_pairs,
        )
