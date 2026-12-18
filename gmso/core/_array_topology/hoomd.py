"""Direct HOOMD GSD snapshot export from an ArrayTopologyStore.

Each connection kind (bond, angle, dihedral, improper) has its own named
orientation helper so canonical member ordering and type-ID assignment
are explicit and easy to follow.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np
import unyt as u

from gmso.core._array_topology.connections import generate_pairs
from gmso.core.box import Box
from gmso.utils.geometry import coord_shift
from gmso.utils.sorting import _natural_sort_key

if TYPE_CHECKING:
    from gmso.core._array_topology.store import ArrayTopologyStore

_MD_UNITS = {
    "energy": u.unyt_quantity(1.0, u.kJ / u.mol),
    "length": u.unyt_quantity(1.0, u.nm),
    "mass": u.unyt_quantity(1.0, u.amu),
    "angle": u.unyt_quantity(1.0, u.rad),
    "dimensionless": u.unyt_quantity(1.0, u.dimensionless),
}

_AKMA_UNITS = {
    "energy": u.unyt_quantity(1.0, u.kcal / u.mol),
    "length": u.unyt_quantity(1.0, u.angstrom),
    "mass": u.unyt_quantity(1.0, u.amu),
    "angle": u.unyt_quantity(1.0, u.rad),
    "dimensionless": u.unyt_quantity(1.0, u.dimensionless),
}


def _normalize_base_units(
    base_units: dict[str, Any] | str | None,
) -> dict[str, Any]:
    """Resolve a unit preset name or partial unit dict into a full unit map."""
    if isinstance(base_units, str):
        if base_units == "MD":
            return dict(_MD_UNITS)
        if base_units == "AKMA":
            return dict(_AKMA_UNITS)
        raise KeyError(f"Unknown base_units preset: {base_units!r}")
    merged = dict(_MD_UNITS)
    if base_units:
        for key, val in base_units.items():
            merged[key] = 1.0 * val if isinstance(val, u.Unit) else val
    return merged


def _compute_box_array(
    store: ArrayTopologyStore,
    box: Box | None,
    length_unit: Any,
) -> np.ndarray:
    """Compute the HOOMD 6-element box array [lx, ly, lz, xy, xz, yz]."""
    if box is not None:
        lx, ly, lz = box.lengths.to_value(length_unit)
        if np.allclose(
            box.angles.to_value(u.degree), [90.0, 90.0, 90.0], rtol=1e-5, atol=1e-8
        ):
            xy, xz, yz = 0.0, 0.0, 0.0
        else:
            unit_vecs = box.get_unit_vectors()
            xy = float(unit_vecs[1][0])
            xz = float(unit_vecs[2][0])
            yz = float(unit_vecs[2][1])
    elif store.n_sites > 0:
        mins = store.positions.min(axis=0)
        maxs = store.positions.max(axis=0)
        scale = float((1.0 * store.positions_unit).to_value(length_unit))
        lx, ly, lz = (maxs - mins) * scale
        xy, xz, yz = 0.0, 0.0, 0.0
    else:
        lx, ly, lz, xy, xz, yz = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0

    return np.array([lx, ly, lz, xy, xz, yz], dtype=np.float64)


def _build_site_key_ranks(
    store: ArrayTopologyStore,
    prefer_atomclass: bool,
    lex_sort: bool = False,
) -> tuple[np.ndarray, list[str]]:
    """Map each site to a sorted integer rank and return the unique label list."""
    all_typed = bool(store.n_sites > 0 and np.all(store.atom_type_ids >= 0))
    if all_typed:
        use_class = prefer_atomclass and all(
            getattr(at, "atomclass", "") != "" for at in store.atom_type_table
        )
        raw_labels = [
            at.atomclass if use_class else at.name for at in store.atom_type_table
        ]
        src_ids = store.atom_type_ids
    else:
        raw_labels = store.name_table
        src_ids = store.name_ids

    unique_sorted = (
        sorted(set(raw_labels))
        if lex_sort
        else sorted(set(raw_labels), key=_natural_sort_key)
    )
    label_to_rank = {lbl: idx for idx, lbl in enumerate(unique_sorted)}
    remap = np.array([label_to_rank[lbl] for lbl in raw_labels], dtype=np.int32)
    site_ranks = (
        np.ascontiguousarray(remap[src_ids], dtype=np.int32)
        if store.n_sites > 0
        else np.empty((0,), dtype=np.int32)
    )
    return site_ranks, unique_sorted


def _orient_bonds(
    members: np.ndarray, site_ranks: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Orient each bond (i, j) so that rank[i] <= rank[j]."""
    groups = np.array(members, dtype=np.int32, copy=True)
    ranks = site_ranks[groups]
    flip = ranks[:, 0] > ranks[:, 1]
    groups[flip] = groups[flip, ::-1]
    ranks[flip] = ranks[flip, ::-1]
    return groups, ranks


def _orient_angles(
    members: np.ndarray, site_ranks: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Orient each angle (i, j, k) so that rank[i] <= rank[k]."""
    groups = np.array(members, dtype=np.int32, copy=True)
    ranks = site_ranks[groups]
    flip = ranks[:, 0] > ranks[:, 2]
    groups[flip] = groups[flip, ::-1]
    ranks[flip] = ranks[flip, ::-1]
    return groups, ranks


def _orient_dihedrals(
    members: np.ndarray, site_ranks: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Orient each dihedral (i, j, k, l) by central ranks (j, k), then outer ranks (i, l)."""
    groups = np.array(members, dtype=np.int32, copy=True)
    ranks = site_ranks[groups]
    flip = (ranks[:, 1] > ranks[:, 2]) | (
        (ranks[:, 1] == ranks[:, 2]) & (ranks[:, 0] > ranks[:, 3])
    )
    groups[flip] = groups[flip, ::-1]
    ranks[flip] = ranks[flip, ::-1]
    return groups, ranks


def _orient_impropers(
    members: np.ndarray, site_ranks: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Keep central site 0 fixed and sort outer sites (1, 2, 3) by rank."""
    groups = np.array(members, dtype=np.int32, copy=True)
    ranks = site_ranks[groups]
    outer_ranks = ranks[:, 1:4]
    order = np.argsort(outer_ranks, axis=1, kind="stable")
    row_idx = np.arange(groups.shape[0])[:, None]
    groups[:, 1:4] = groups[:, 1:4][row_idx, order]
    ranks[:, 1:4] = outer_ranks[row_idx, order]
    return groups, ranks


def _decode_type_names(
    unique_keys: np.ndarray, width: int, labels: list[str]
) -> list[str]:
    """Convert base-N encoded integer keys back into hyphen-separated type strings."""
    base = len(labels)
    type_names: list[str] = []
    for key in unique_keys:
        rem = int(key)
        parts: list[str] = []
        for _ in range(width):
            rem, digit = divmod(rem, base)
            parts.append(labels[digit])
        parts.reverse()
        type_names.append("-".join(parts))
    return type_names


def _assign_type_ids(
    oriented_ranks: np.ndarray, labels: list[str]
) -> tuple[np.ndarray, list[str]]:
    """Assign a dense int32 typeid per connection and build the unique type-name list."""
    n_labels = len(labels)
    width = oriented_ranks.shape[1]

    if n_labels > 0 and n_labels**width < np.iinfo(np.int64).max:
        # Encode each row's rank tuple as one base-N int64 for fast 1D np.unique.
        row_keys = np.zeros(oriented_ranks.shape[0], dtype=np.int64)
        for col in range(width):
            row_keys = row_keys * n_labels + oriented_ranks[:, col]
        unique_keys, inverse = np.unique(row_keys, return_inverse=True)
        type_names = _decode_type_names(unique_keys, width, labels)
    else:
        unique_rows, inverse = np.unique(
            oriented_ranks, axis=0, return_inverse=True
        )
        type_names = [
            "-".join(labels[int(r)] for r in row) for row in unique_rows
        ]

    return np.ascontiguousarray(inverse, dtype=np.int32), type_names


def _populate_particles(
    snap: Any,
    store: ArrayTopologyStore,
    box_lengths: np.ndarray,
    resolved_units: dict[str, Any],
    shift_coords: bool,
) -> None:
    """Fill particle positions, masses, charges, orientations, and types on a GSD frame."""
    length_unit = resolved_units["length"]
    mass_unit = resolved_units["mass"]
    energy_unit = resolved_units["energy"]

    pos_scale = float((1.0 * store.positions_unit).to_value(length_unit))
    xyz = store.positions * pos_scale if pos_scale != 1.0 else store.positions.copy()
    if shift_coords and store.n_sites > 0:
        xyz = coord_shift(xyz, u.unyt_array(box_lengths))

    mass_scale = float((1.0 * store.mass_unit).to_value(mass_unit))
    masses = np.where(np.isnan(store.masses), 0.0, store.masses).astype(np.float64)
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
    charges = np.where(np.isnan(store.charges), 0.0, store.charges).astype(np.float64)
    charges /= charge_factor

    typeids, unique_ptypes = _build_site_key_ranks(
        store, prefer_atomclass=False, lex_sort=True
    )

    snap.particles.N = store.n_sites
    snap.particles.types = unique_ptypes
    snap.particles.position = xyz
    snap.particles.typeid = typeids
    snap.particles.mass = masses
    snap.particles.charge = charges
    snap.particles.orientation = np.tile(
        np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64), (store.n_sites, 1)
    )


def _populate_special_pairs(
    snap: Any, store: ArrayTopologyStore, scaling_factors: np.ndarray
) -> None:
    """Fill special nonbonded pairs on a GSD frame from scaling factors."""
    pairs_dict = generate_pairs(
        bond_members=store.bond_members,
        angle_members=store.angle_members,
        dihedral_members=store.dihedral_members,
        scaling_factors=scaling_factors,
        refer_from_scaling_factor=True,
    )
    non_empty = [arr for arr in pairs_dict.values() if arr.shape[0] > 0]
    if not non_empty:
        snap.pairs.N = 0
        snap.pairs.group = np.empty((0, 2), dtype=np.int32)
        snap.pairs.types = []
        snap.pairs.typeid = np.empty((0,), dtype=np.int32)
        return

    all_pairs = (
        non_empty[0]
        if len(non_empty) == 1
        else np.ascontiguousarray(np.vstack(non_empty), dtype=np.int32)
    )
    pair_ranks, pair_labels = _build_site_key_ranks(
        store, prefer_atomclass=False, lex_sort=True
    )
    groups, oriented_ranks = _orient_bonds(all_pairs, pair_ranks)
    typeids, type_names = _assign_type_ids(oriented_ranks, pair_labels)

    snap.pairs.N = int(groups.shape[0])
    snap.pairs.group = groups
    snap.pairs.types = type_names
    snap.pairs.typeid = typeids


def _populate_connections(snap: Any, store: ArrayTopologyStore) -> None:
    """Fill bonds, angles, dihedrals, and impropers on a GSD frame."""
    specs = (
        ("bonds", store.bond_members, _orient_bonds),
        ("angles", store.angle_members, _orient_angles),
        ("dihedrals", store.dihedral_members, _orient_dihedrals),
        ("impropers", store.improper_members, _orient_impropers),
    )
    if not any(members.shape[0] > 0 for _, members, _ in specs):
        return

    conn_ranks, conn_labels = _build_site_key_ranks(
        store, prefer_atomclass=True, lex_sort=False
    )
    for attr_name, members, orient_fn in specs:
        if members.shape[0] == 0:
            continue
        groups, oriented_ranks = orient_fn(members, conn_ranks)
        typeids, type_names = _assign_type_ids(oriented_ranks, conn_labels)
        section = getattr(snap, attr_name)
        section.N = int(groups.shape[0])
        section.types = type_names
        section.typeid = typeids
        section.group = groups


def store_to_gsd_snapshot(
    store: ArrayTopologyStore,
    box: Box | None,
    scaling_factors: np.ndarray,
    base_units: dict[str, Any] | str | None = None,
    shift_coords: bool = True,
    parse_special_pairs: bool = True,
):
    """Export an ArrayTopologyStore directly to a ``gsd.hoomd.Frame``."""
    import gsd.hoomd

    resolved_units = _normalize_base_units(base_units)
    snap = gsd.hoomd.Frame()
    snap.configuration.step = 0
    snap.configuration.dimensions = 3

    box_arr = _compute_box_array(store, box, resolved_units["length"])
    snap.configuration.box = box_arr

    _populate_particles(snap, store, box_arr[:3], resolved_units, shift_coords)
    if parse_special_pairs:
        _populate_special_pairs(snap, store, scaling_factors)
    _populate_connections(snap, store)

    return snap, resolved_units
