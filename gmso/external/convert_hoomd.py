"""Convert GMSO Topology to GSD snapshot."""

import copy
import itertools
import json
import re
from collections import OrderedDict

import numpy as np
import unyt as u
from unyt.array import allclose_units

from gmso.core.views import PotentialFilters
from gmso.core.virtual_site import VirtualSite
from gmso.core.virtual_type import VirtualType
from gmso.exceptions import EngineIncompatibilityError
from gmso.lib.potential_templates import PotentialTemplateLibrary
from gmso.utils.connectivity import generate_pairs_lists
from gmso.utils.conversions import convert_ryckaert_to_opls
from gmso.utils.expression import NullPotentialExpression
from gmso.utils.geometry import coord_shift, moment_of_inertia
from gmso.utils.io import has_gsd, has_hoomd
from gmso.utils.nonbonded import (
    explicit_pair_types,
    lj_reference_potentials,
    mix_sigma_epsilon,
)
from gmso.utils.sorting import (
    sort_by_classes,
    sort_by_types,
    sort_connection_members,
)
from gmso.utils.units import convert_params_units

if has_gsd:
    import gsd.hoomd
if has_hoomd:
    import hoomd
    from hoomd.data.typeconverter import RequiredArg

    hoomd_version = hoomd.version.version.split(".")
else:
    hoomd_version = None

import logging

logger = logging.getLogger(__name__)

# Note, charge will always be assumed to be in elementary_charge
MD_UNITS = {
    "energy": u.kJ / u.mol,
    "length": u.nm,
    "mass": u.g / u.mol,  # aka amu
}

AKMA_UNITS = {
    "energy": u.kcal / u.mol,
    "length": u.angstrom,
    "mass": u.g / u.mol,  # aka amu
}

# Parameters that make a pair contribute no force, keyed by hoomd.md.pair class name.
# Exponents and decay lengths keep valid values, since only the prefactors vanish.
OFF_PARAMETERS = {
    "LJ": {"sigma": 0.0, "epsilon": 0.0},
    "LJ0804": {"sigma": 0.0, "epsilon": 0.0},
    "LJ1208": {"sigma": 0.0, "epsilon": 0.0},
    "DPD": {"A": 0.0, "gamma": 0.0},
    "Buckingham": {"A": 0.0, "rho": 1.0, "C": 0.0},
    "Mie": {"epsilon": 0.0, "sigma": 0.0, "n": 12.0, "m": 6.0},
}


def get_cell_nlist(top, buffer=0.4):
    """Create a cell neighborlist for use in hoomd-blue based on top.scaling_factors"""
    nb_scaling_factors, coul_scaling_factors = top.scaling_factors
    hasRigid = any(site.molecule.isrigid for site in top.sites if site.molecule)
    if all(top.scaling_factors[0] == top.scaling_factors[1]):
        outVals = None
    else:
        outVals = []  # store neighborlists
    for scalar in [nb_scaling_factors, coul_scaling_factors]:
        exclusions = []
        for i, val in enumerate(scalar):
            if val == 1:  # skip values that are not exclusions
                continue
            if i == 0:
                exclusions.append("bond")
            else:
                exclusions.append(f"1-{i + 2}")
        if hasRigid:
            exclusions.append("body")
        if outVals is None:
            outVals = hoomd.md.nlist.Cell(exclusions=exclusions, buffer=buffer)
            return outVals, outVals  # return same neighborlist twice
        else:
            outVals.append(hoomd.md.nlist.Cell(exclusions=exclusions, buffer=buffer))
    return outVals


def to_gsd_snapshot(
    top,
    base_units=None,
    shift_coords=True,
    parse_special_pairs=True,
    auto_scale=False,
):
    """Create a gsd.hoomd.Frame objcet (HOOMD default data format).

    The gsd snapshot defines the topology of HOOMD-blue simulations. This file
    can be used as a starting point for a HOOMD-blue simulation, for analysis,
    and for visualization in various tools.

    Parameters
    ----------
    top : gmso.Topology
        gmso.Topology object
    filename : str
        Path of the output file.
    base_units : dict or str, optional, default=None
        The dictionary of base units to be converted to. Entries restricted to
        "energy", "length", and "mass". There is also option to used predefined
        unit systems ("MD" or "AKMA" provided as string). If None is provided,
        base units are inferred from the topology.
    shift_coords : bool, optional, default=True
        Shift coordinates from (0, L) to (-L/2, L/2) if necessary.
    parse_special_pairs : bool, optional, default=True
        Writes out special pair information necessary to correctly use the OPLS
        fudged 1,4 interactions in HOOMD.
    auto_scale : bool, optional, default=False
        Automatically scaling relevant length, energy and mass units.
        Referenced mass unit is obtained from sites' masses.
        Referenced energy and distance are the largest sigma and epsilon of the atom types
        and PairPotentialTypes. This requires every nonbonded expression to be Lennard-Jones
        12-6, 8-4, 12-8 or Mie; otherwise, provide base_units instead.
        If the topology is not typed, the referenced length and energy are set to 1.

    Returns
    -------
    gsd_snapshot : gsd.hoomd.Frame
        Converted HOOMD snapshot. Always returned.
    base_units : dict
        Base units dictionary used during the conversion. Always returned.
    rigid_info : hoomd.md.constrain.Rigid
        A HOOMD constraint object storing constituent particle information
        needed to run rigid body simulations in HOOMD-blue.
        Only returned when sites with ``site.molecule.isrigid = True``
        are found in the topology.

    Notes
    -----
    Force field parameters are not written to the GSD file and must be
    generated separately using
    ``gmso.external.convert_hoomd.to_hoomd_forcefield()``.

    When using mBuild and GMSO to initialise rigid body simulations with
    HOOMD-blue, set ``site.molecule.isrigid = True``.  If the topology
    contains a mix of rigid and flexible molecules, the rigid molecules
    must appear first in the GMSO topology hierarchy (and therefore first
    in the mBuild Compound hierarchy).

    For more information about rigid body simulations in HOOMD-blue see
    https://hoomd-blue.readthedocs.io/en/latest/tutorial/06-Modelling-Rigid-Bodies/00-index.html

    For information on the ``base_units`` dictionary see
    https://hoomd-blue.readthedocs.io/en/latest/units.html#base-units

    Examples
    --------
    Rigid benzene + flexible ethane system (benzene must be passed first
    so it sits at the top of the mBuild Compound hierarchy):

    .. code-block:: python

        ethane = mb.lib.molecules.Ethane()
        ethane.name = "ethane"
        benzene = mb.load("c1ccccc1", smiles=True)
        benzene.name = "benzene"
        box = mb.fill_box([benzene, ethane], n_compounds=[1, 1], box=[2, 2, 2])
        top = from_mbuild(box)
        for site in top.sites:
            if site.molecule.name == "benzene":
                site.molecule.isrigid = True
        snapshot, refs, rigid = to_gsd_snapshot(top)

    """
    if has_hoomd and int(hoomd_version[0]) < 4:
        raise EngineIncompatibilityError(
            "GMSO is only compatible with HOOMD-blue >= 4.0"
        )
    if (
        getattr(top, "_soa", None) is not None
        and not auto_scale
        and not any(m.isrigid for m in top._soa.molecule_table)
    ):
        return top._soa.to_gsd_snapshot(
            box=top.box,
            scaling_factors=top._scaling_factors,
            base_units=base_units,
            shift_coords=shift_coords,
            parse_special_pairs=parse_special_pairs,
        )
    base_units = _validate_base_units(base_units, top, auto_scale)
    gsd_snapshot = gsd.hoomd.Frame()

    gsd_snapshot.configuration.step = 0
    gsd_snapshot.configuration.dimensions = 3

    # Write box information
    (lx, ly, lz, xy, xz, yz) = _prepare_box_information(top)

    lx = lx.to_value(base_units["length"])
    ly = ly.to_value(base_units["length"])
    lz = lz.to_value(base_units["length"])

    gsd_snapshot.configuration.box = np.array([lx, ly, lz, xy, xz, yz])

    logger.info(
        "Only writing particle, bond, sangle, proper and improper dihedral information."
        "Special pairs are not currently written to GSD files",
    )
    # Create Molecule and Site index map Info
    moleculeDict, site_indexMap, uniqueMoleculeODict = (
        _organize_generate_topology_molecule_info(top)
    )

    n_rigid, rigid_info = _parse_particle_information(
        gsd_snapshot,
        top,
        base_units,
        shift_coords,
        u.unyt_array([lx, ly, lz]),
        moleculeDict,
        uniqueMoleculeODict,
    )

    if parse_special_pairs:
        _parse_pairs_information(gsd_snapshot, top, site_indexMap, n_rigid)
    if top.n_bonds > 0:
        _parse_bond_information(gsd_snapshot, top, site_indexMap, n_rigid)
    if top.n_angles > 0:
        _parse_angle_information(gsd_snapshot, top, site_indexMap, n_rigid)
    if top.n_dihedrals > 0:
        _parse_dihedral_information(gsd_snapshot, top, site_indexMap, n_rigid)
    if top.n_impropers > 0:
        _parse_improper_information(gsd_snapshot, top, site_indexMap, n_rigid)

    if rigid_info:
        return gsd_snapshot, base_units, rigid_info
    else:
        return gsd_snapshot, base_units


def to_hoomd_snapshot(
    top,
    base_units=None,
    shift_coords=True,
    parse_special_pairs=True,
    auto_scale=False,
):
    """Create a hoomd.Snapshot objcet (HOOMD default data format).

    The Hoomd snapshot defines the topology of HOOMD-blue simulations. This file
    can be used as a starting point for a HOOMD-blue simulation, for analysis,
    and for visualization in various tools.

    Parameters
    ----------
    top : gmso.Topology
        gmso.Topology object
    filename : str
        Path of the output file.
    base_units : dict or str, optional, default=None
        The dictionary of base units to be converted to. Entries restricted to
        "energy", "length", and "mass". There is also option to used predefined
        unit systems ("MD" or "AKMA" provided as string). If None is provided,
        base units are inferred from the topology.
    shift_coords : bool, optional, default=True
        Shift coordinates from (0, L) to (-L/2, L/2) if necessary.
    parse_special_pairs : bool, optional, default=True
        Writes out special pair information necessary to correctly use the OPLS
        fudged 1,4 interactions in HOOMD.
    auto_scale : bool, optional, default=False
        Automatically scaling relevant length, energy and mass units.
        Referenced mass unit is obtained from sites' masses.
        Referenced energy and distance are the largest sigma and epsilon of the atom types
        and PairPotentialTypes. This requires every nonbonded expression to be Lennard-Jones
        12-6, 8-4, 12-8 or Mie; otherwise, provide base_units instead.
        If the topology is not typed, the referenced length and energy are set to 1.

    Returns
    -------
    hoomd_snapshot : hoomd.Snapshot
        Converted HOOMD snapshot. Always returned.
    base_units : dict
        Base units dictionary used during the conversion. Always returned.
    rigid_info : hoomd.md.constrain.Rigid
        A HOOMD constraint object storing constituent particle information
        needed to run rigid body simulations in HOOMD-blue.
        Only returned when sites with ``site.molecule.isrigid = True``
        are found in the topology.

    Notes
    -----
    Force field parameters are not written to the snapshot and must be
    generated separately using
    ``gmso.external.convert_hoomd.to_hoomd_forcefield()``.

    When using mBuild and GMSO to initialise rigid body simulations with
    HOOMD-blue, set ``site.molecule.isrigid = True``.  If the topology
    contains a mix of rigid and flexible molecules, the rigid molecules
    must appear first in the GMSO topology hierarchy (and therefore first
    in the mBuild Compound hierarchy).

    For more information about rigid body simulations in HOOMD-blue see
    https://hoomd-blue.readthedocs.io/en/latest/tutorial/06-Modelling-Rigid-Bodies/00-index.html

    For information on the ``base_units`` dictionary see
    https://hoomd-blue.readthedocs.io/en/latest/units.html#base-units

    Examples
    --------
    Rigid benzene + flexible ethane system (benzene must be passed first
    so it sits at the top of the mBuild Compound hierarchy):

    .. code-block:: python

        ethane = mb.lib.molecules.Ethane()
        ethane.name = "ethane"
        benzene = mb.load("c1ccccc1", smiles=True)
        benzene.name = "benzene"
        box = mb.fill_box([benzene, ethane], n_compounds=[1, 1], box=[2, 2, 2])
        top = from_mbuild(box)
        for site in top.sites:
            if site.molecule.name == "benzene":
                site.molecule.isrigid = True
        snapshot, refs, rigid = to_hoomd_snapshot(top)
    """
    if int(hoomd_version[0]) < 4:
        raise EngineIncompatibilityError(
            "GMSO is only compatible with HOOMD-blue >= 4.0"
        )
    base_units = _validate_base_units(base_units, top, auto_scale)
    hoomd_snapshot = hoomd.Snapshot()

    # Write box information
    (lx, ly, lz, xy, xz, yz) = _prepare_box_information(top)

    lx = lx.to_value(base_units["length"])
    ly = ly.to_value(base_units["length"])
    lz = lz.to_value(base_units["length"])

    hoomd_snapshot.configuration.box = hoomd.Box(
        Lx=lx, Ly=ly, Lz=lz, xy=xy, xz=xz, yz=yz
    )

    logger.info(
        "Only writing particle, bond, angle, proper and improper dihedral information."
        "Special pairs are not currently written to GSD files",
    )

    moleculeDict, site_indexMap, uniqueMoleculeODict = (
        _organize_generate_topology_molecule_info(top)
    )

    n_rigid, rigid_info = _parse_particle_information(
        hoomd_snapshot,
        top,
        base_units,
        shift_coords,
        u.unyt_array([lx, ly, lz]),
        moleculeDict,
        uniqueMoleculeODict,
    )
    if parse_special_pairs:
        _parse_pairs_information(hoomd_snapshot, top, site_indexMap, n_rigid)
    if top.n_bonds > 0:
        _parse_bond_information(hoomd_snapshot, top, site_indexMap, n_rigid)
    if top.n_angles > 0:
        _parse_angle_information(hoomd_snapshot, top, site_indexMap, n_rigid)
    if top.n_dihedrals > 0:
        _parse_dihedral_information(hoomd_snapshot, top, site_indexMap, n_rigid)
    if top.n_impropers > 0:
        _parse_improper_information(hoomd_snapshot, top, site_indexMap, n_rigid)

    hoomd_snapshot.wrap()
    if rigid_info:
        return hoomd_snapshot, base_units, rigid_info
    else:
        return hoomd_snapshot, base_units


def to_hoomd_forcefield(
    top,
    r_cut,
    nlist=None,
    pppm_kwargs=None,
    base_units=None,
    auto_scale=False,
    kT=None,
):
    """Convert the potential portion of a typed GMSO to hoomd forces.

    Parameters
    ----------
    top : gmso.Topology
        The typed topology to be converted
    r_cut : float
        r_cut for the nonbonded forces.
    nlist : hoomd.md.nlist.NeighborList or tuple or list or None, optional, default=None
        Neighborlist object to use for nonbonded forcefield. Can also be a list or tuple of neighborlists
        where the first neighborlist is used for nonbonded pair forces, and the second with coulombic forces.
        If None, the default value used will be a hoomd.md.nlist.Cell(exclusions=exclusions, buffer=0.4).
    pppm_kwargs : dict
        Keyword arguments to pass to hoomd.md.long_range.make_pppm_coulomb_forces().
        Default is {"resolution": (8, 8, 8), "order": 4}
    base_units : dict or str, optional, default=None
        The dictionary of base units to be converted to. Entries restricted to
        "energy", "length", and "mass". There is also option to used predefined
        unit systems ("MD" or "AKMA" provided as string). If None is provided,
        base units are inferred from the topology.
    auto_scale : bool, optional, default=False
        Automatically scaling relevant length, energy and mass units.
        Referenced mass unit is obtained from sites' masses.
        Referenced energy and distance are the largest sigma and epsilon of the atom types
        and PairPotentialTypes. This requires every nonbonded expression to be Lennard-Jones
        12-6, 8-4, 12-8 or Mie; otherwise, provide base_units instead.
        If the topology is not typed, the referenced length and energy are set to 1.
    kT : float, optional, default None
        Set the kT parameter for running simulations with hoomd.md.pair.DPD forces. If none and these forces are
        present in top.pairpotential_types, will raise an error. Please convert to units of [energy]
        using base_units to ensure proper value is passed.

    Returns
    -------
    forces : dict
        HOOMD forces converted from all available PotentialTypes of the provided
        GMSO Topology. Converted are grouped by their category (as key of the
        dictionary), namely, "nonbonded", "bonds", "angles", "dihedrals", and "impropers".
    base_units : dict
        Base units dictionary utilized during the conversion.

    Notes
    -----
    Lennard-Jones 12-6, 8-4, 12-8, Buckingham and Mie PairPotentialTypes
    override the corresponding type pairs. Mie exponents are not combined;
    unlike exponents require an explicit pair.

    Special-pair scaling is supported for Lennard-Jones 12-6. With the default
    neighbor list, fractionally scaled pairs for Buckingham, Mie, LJ 8-4 and
    LJ 12-8 are excluded and contribute no force. A warning lists the affected
    type pairs.

    """
    if int(hoomd_version[0]) < 4:
        raise EngineIncompatibilityError(
            "GMSO is only compatible with HOOMD-blue >= 4.0"
        )
    if pppm_kwargs is None:
        pppm_kwargs = {"resolution": (8, 8, 8), "order": 4}
    potential_types = _validate_compatibility(top)
    base_units = _validate_base_units(base_units, top, auto_scale)

    # Reference json dict of all the potential in the PotentialTemplate
    potential_refs = {}
    for json_file in PotentialTemplateLibrary().json_refs:
        with open(json_file) as f:
            cont = json.load(f)
        potential_refs[cont["name"]] = cont

    # convert nonbonded potentials
    forces = {
        "nonbonded": _parse_nonbonded_forces(
            top,
            r_cut,
            nlist,
            potential_types,
            potential_refs,
            pppm_kwargs,
            base_units,
            kT,
        ),
        "bonds": _parse_bond_forces(
            top,
            potential_types,
            potential_refs,
            base_units,
        ),
        "angles": _parse_angle_forces(
            top,
            potential_types,
            potential_refs,
            base_units,
        ),
        "dihedrals": _parse_dihedral_forces(
            top,
            potential_types,
            potential_refs,
            base_units,
        ),
        "impropers": _parse_improper_forces(
            top,
            potential_types,
            potential_refs,
            base_units,
        ),
    }

    return forces, base_units


def _parse_particle_information(
    snapshot,
    top,
    base_units,
    shift_coords,
    box_lengths,
    moleculeDict,
    uniqueMoleculeODict,
):
    """Parse site information from topology.

    Parameters
    ----------
    snapshot : gsd.hoomd.Frame or hoomd.Snapshot
        The target Snapshot object.
    top : gmso.Topology
        Topology object holding system information.
    base_units : dict
        The dictionary holding base units (mass, length, and energy)
    shift_coords : bool
        If True, shift coordinates from (0, L) to (-L/2, L/2) if neccessary.
    box_lengths : [] of length 3
        Lengths of box in x, y, z
    moleculeDict : dictionary of molecule.name : [[sites_molecule2],[sites_molecule1]...]
        Sorted info about all sites to index into topology
    uniqueMoleculeODict : ordered_dict with keys of str, values of int
        Sorted list of moleculesNames as strings, with indexes being the molecule start index.
    """
    length_unit = base_units["length"]
    mass_unit = base_units["mass"]
    energy_unit = base_units["energy"]

    # --- Collect per-site data, handling both regular sites and virtual sites ---
    xyz = []
    types = []
    masses = []
    charges = []
    rigid_ids = []
    n_prior_molecules = 0
    has_rigid = any(site.molecule and site.molecule.isrigid for site in top.sites)

    if has_rigid:
        logger.warning(
            "Rigid bodies are detected. Particles may be grouped "
            "and reindexed according to Molecule labels in the Topology. "
            "Double check the particle ordering in the gsd snapshot."
        )
        for moleculeName in uniqueMoleculeODict:
            for moleculeNumber, sitesList in enumerate(moleculeDict[moleculeName]):
                for site in sitesList:
                    if isinstance(site, VirtualSite):
                        xyz.append(site.position())
                        types.append(
                            site.name
                            if site.virtual_type is None
                            else site.virtual_type.name
                        )
                        masses.append(0 * u.amu)
                    else:
                        xyz.append(site.position)
                        types.append(
                            site.name if site.atom_type is None else site.atom_type.name
                        )
                        masses.append(site.mass)
                    charges.append(
                        site.charge if site.charge else 0 * u.elementary_charge
                    )
                    rigid_ids.append(
                        site.molecule.number + n_prior_molecules
                        if site.molecule.isrigid
                        else -1
                    )
            n_prior_molecules += site.molecule.number + 1
    else:
        for site in itertools.chain(top.sites, top.virtual_sites):
            if isinstance(site, VirtualSite):
                xyz.append(site.position())
                types.append(
                    site.name if site.virtual_type is None else site.virtual_type.name
                )
                masses.append(0 * u.amu)
            else:
                xyz.append(site.position)
                types.append(
                    site.name if site.atom_type is None else site.atom_type.name
                )
                masses.append(site.mass)
            charges.append(site.charge if site.charge else 0 * u.elementary_charge)
            rigid_ids.append(-1)

    # Convert to correct units, then strip to plain numpy for speed
    xyz = u.unyt_array(xyz).to_value(length_unit)
    masses = u.unyt_array(masses).to_value(mass_unit)
    charges = u.unyt_array(charges).to_value(u.elementary_charge)
    n_particles = len(types)

    if shift_coords:
        logger.info("Shifting coordinates to [-L/2, L/2]")
        xyz = coord_shift(xyz, box_lengths)

    # --- Build type IDs with dict lookup instead of list.index() ---
    unique_types = sorted(set(types))
    type_to_id = {t: idx for idx, t in enumerate(unique_types)}
    typeids = np.array([type_to_id[t] for t in types], dtype=np.int32)

    # Default orientations and moments of inertia
    moment_of_inertias = np.tile([1.0, 0.0, 0.0], (n_particles, 1))
    orientations = np.tile([1.0, 0.0, 0.0, 0.0], (n_particles, 1))

    # --- Rigid body handling ---
    if has_rigid:
        if not has_hoomd:
            raise ImportError(
                "HOOMD-blue is required to convert topologies with rigid bodies."
            )
        rigid_ids = np.array(rigid_ids, dtype=np.int64)

        # Validate hierarchy: all rigid sites must precede non-rigid sites
        non_rigid_mask = rigid_ids == -1
        if non_rigid_mask.any():
            first_neg_index = int(np.argmax(non_rigid_mask))
            if not non_rigid_mask[first_neg_index:].all():
                raise RuntimeError(
                    "When using a combination of rigid and non-rigid molecules, "
                    "all of the rigid molecules must come first in the mBuild/GMSO hierarchy."
                )

        rigid_body_sets = {}
        for site in top.sites:
            if site.molecule.isrigid:
                if site.molecule.name in rigid_body_sets:
                    rigid_body_sets[site.molecule.name].add(
                        site.molecule.number + uniqueMoleculeODict[site.molecule.name]
                    )
                else:
                    rigid_body_sets[site.molecule.name] = {
                        site.molecule.number + uniqueMoleculeODict[site.molecule.name]
                    }

        n_rigid_types = len(rigid_body_sets)
        n_rigid = sum(len(mols) for mols in rigid_body_sets.values())

        # Plain numpy placeholders (units already stripped above)
        rigid_charges = np.zeros(n_rigid)
        rigid_masses = np.zeros(n_rigid)
        rigid_xyz = np.zeros((n_rigid, 3))
        rigid_moits = np.zeros((n_rigid, 3))
        rigid_orientations = np.tile([1.0, 0.0, 0.0, 0.0], (n_rigid, 1))

        # Build rigid type IDs
        rigid_type_ids = np.empty(n_rigid, dtype=np.int32)
        offset = 0
        for i, rigid_type in enumerate(rigid_body_sets):
            count = len(rigid_body_sets[rigid_type])
            rigid_type_ids[offset : offset + count] = i
            offset += count

        # Precompute group indices for each rigid body ID
        group_indices_map = {}
        for i in range(n_particles):
            rid = rigid_ids[i]
            if rid != -1:
                if rid not in group_indices_map:
                    group_indices_map[rid] = []
                group_indices_map[rid].append(i)
        for rid, item in group_indices_map.items():
            group_indices_map[rid] = np.array(item, dtype=np.intp)

        rigid_constraint = hoomd.md.constrain.Rigid()
        mol_count = 0

        for rigid_mol, value in rigid_body_sets.items():
            sorted_ids = sorted(value)
            for idx, _id in enumerate(sorted_ids):
                group_indices = group_indices_map[_id]
                group_positions = xyz[group_indices]
                group_masses = masses[group_indices]

                total_mass = group_masses.sum()
                com_xyz = (group_positions.T * group_masses).sum(axis=1) / total_mass

                pos_idx = idx + mol_count
                rigid_masses[pos_idx] = total_mass
                rigid_xyz[pos_idx] = com_xyz
                rigid_moits[pos_idx] = moment_of_inertia(
                    group_positions, group_masses, com_xyz
                )

                if idx == 0:
                    const_ids = typeids[group_indices]
                    const_types = [unique_types[i] for i in const_ids]
                    group_orientations = [[1, 0, 0, 0] for _ in group_indices]
                    rigid_constraint.body[rigid_mol] = {
                        "constituent_types": const_types,
                        "positions": group_positions,
                        "orientations": group_orientations,
                    }
            mol_count += len(value)

        # Prepend rigid body data
        unique_types = list(rigid_body_sets.keys()) + unique_types
        typeids = np.concatenate((rigid_type_ids, typeids + n_rigid_types))
        masses = np.concatenate((rigid_masses, masses))
        xyz = np.concatenate((rigid_xyz, xyz))
        charges = np.concatenate((rigid_charges, charges))
        orientations = np.concatenate((rigid_orientations, orientations), axis=0)
        moment_of_inertias = np.concatenate((rigid_moits, moment_of_inertias), axis=0)
        rigid_id_tags = np.concatenate((np.arange(n_rigid), rigid_ids))
    else:
        n_rigid = 0
        rigid_constraint = None

    # Compute charge factor (strip to float for consistency)
    e0 = u.physical_constants.eps_0.in_units(
        u.elementary_charge**2 / (energy_unit * length_unit)
    )
    charge_factor = (4.0 * np.pi * e0 * length_unit * energy_unit) ** 0.5
    charge_factor = charge_factor.to_value(u.elementary_charge)

    # --- Write snapshot ---
    is_hoomd_snapshot = has_hoomd and isinstance(snapshot, hoomd.Snapshot)
    snapshot.particles.N = n_particles + n_rigid
    snapshot.particles.types = unique_types

    if is_hoomd_snapshot:
        snapshot.particles.position[0:] = xyz
        snapshot.particles.typeid[0:] = typeids
        snapshot.particles.mass[0:] = masses
        snapshot.particles.charge[0:] = charges / charge_factor
        snapshot.particles.orientation[0:] = orientations
        if n_rigid:
            snapshot.particles.body[0:] = rigid_id_tags
            snapshot.particles.moment_inertia[0:] = moment_of_inertias
    else:  # gsd.hoomd.Frame
        snapshot.particles.position = xyz
        snapshot.particles.typeid = typeids
        snapshot.particles.mass = masses
        snapshot.particles.charge = charges / charge_factor
        snapshot.particles.orientation = orientations
        if n_rigid:
            snapshot.particles.body = rigid_id_tags
            snapshot.particles.moment_inertia = moment_of_inertias
    return n_rigid, rigid_constraint


def _parse_pairs_information(snapshot, top, site_indexMap, n_rigid=0):
    """Parse scaled pair types.

    Parameters
    ----------
    snapshot : gsd.hoomd.Frame or hoomd.Snapshot
        The target Snapshot object.
    top : gmso.Topology
        Topology object holding system information
    indexMap : Dict of site : index
        Preorganized hashable map for site indexes
    n_rigid : int
        The number of rigid bodies found in `_parse_particle_information()`
        Used to adjust pair group indices.

    """
    pair_types = []
    pair_type_to_id = {}
    pair_typeids = []
    pairs = []

    scaled_pairs = []
    pairs_dict = generate_pairs_lists(top, refer_from_scaling_factor=True)
    for pair_type in pairs_dict:
        scaled_pairs.extend(pairs_dict[pair_type])

    for pair in scaled_pairs:
        if pair[0].atom_type and pair[1].atom_type:
            pair.sort(key=lambda site: site.atom_type.name)
            pair_type = f"{pair[0].atom_type.name}-{pair[1].atom_type.name}"
        else:
            pair.sort(key=lambda site: site.name)
            pair_type = f"{pair[0].name}-{pair[1].name}"
        type_id = pair_type_to_id.get(pair_type)
        if type_id is None:
            type_id = len(pair_types)
            pair_type_to_id[pair_type] = type_id
            pair_types.append(pair_type)
        pair_typeids.append(type_id)
        pairs.append(
            (site_indexMap[pair[0]] + n_rigid, site_indexMap[pair[1]] + n_rigid)
        )

    if has_hoomd and isinstance(snapshot, hoomd.Snapshot):
        snapshot.pairs.N = len(pairs)
        snapshot.pairs.group[:] = np.reshape(pairs, (-1, 2))
        snapshot.pairs.types = pair_types
        snapshot.pairs.typeid[:] = pair_typeids
    elif isinstance(snapshot, gsd.hoomd.Frame):
        snapshot.pairs.N = len(pairs)
        snapshot.pairs.group = np.reshape(pairs, (-1, 2))
        snapshot.pairs.types = pair_types
        snapshot.pairs.typeid = pair_typeids


def _parse_bond_information(snapshot, top, site_indexMap, n_rigid=0):
    """Parse bonds information from topology.

    Parameters
    ----------
    snapshot : gsd.hoomd.Frame or hoomd.Snapshot
        The target Snapshot object.
    top : gmso.Topology
        Topology object holding system information
    indexMap : Dict of site : index
        Preorganized hashable map for site indexes
    n_rigid : int
        The number of rigid bodies found in `_parse_particle_information()`
        Used to adjust bond group indices.

    """
    snapshot.bonds.N = top.n_bonds
    logger.info(f"{top.n_bonds} bonds detected")
    bond_groups = []
    bond_typeids = []
    bond_types = []

    for bond in top.bonds:
        if all(site.atom_type for site in bond.connection_members):
            if bond.connection_members[0].atom_type.atomclass != "":
                connection_members = sort_connection_members(bond, "atomclass")
                bond_type = "-".join(
                    [site.atom_type.atomclass for site in connection_members]
                )
            else:
                connection_members = sort_connection_members(bond, "atom_type")
                bond_type = "-".join(
                    [site.atom_type.name for site in connection_members]
                )
        else:
            connection_members = sort_connection_members(bond, "name")
            bond_type = "-".join([site.name for site in connection_members])

        bond_types.append(bond_type)
        bond_groups.append(
            tuple(site_indexMap[site] + n_rigid for site in connection_members)
        )
    unique_bond_types = list(set(bond_types))
    type_to_id = {btype: i for i, btype in enumerate(unique_bond_types)}
    bond_typeids = [type_to_id[btype] for btype in bond_types]  # O(n)

    if has_hoomd and isinstance(snapshot, hoomd.Snapshot):
        snapshot.bonds.types = unique_bond_types
        snapshot.bonds.typeid[:] = bond_typeids
        snapshot.bonds.group[:] = bond_groups
    elif isinstance(snapshot, gsd.hoomd.Frame):
        snapshot.bonds.types = unique_bond_types
        snapshot.bonds.typeid = bond_typeids
        snapshot.bonds.group = bond_groups

    logger.info(f"{len(unique_bond_types)} unique bond types detected")


def _parse_angle_information(snapshot, top, site_indexMap, n_rigid=0):
    """Parse angles information from topology.

    Parameters
    ----------
    snapshot : gsd.hoomd.Frame or hoomd.Snapshot
        The target Snapshot object.
    top : gmso.Topology
        Topology object holding system information
    indexMap : Dict of site : index
        Preorganized hashable map for site indexes
    n_rigid : int
        The number of rigid bodies found in `_parse_particle_information()`
        Used to adjust angle group indices.

    """
    snapshot.angles.N = top.n_angles
    unique_angle_types = set()
    angle_typeids = []
    angle_groups = []
    angle_types = []

    for angle in top.angles:
        if all(site.atom_type for site in angle.connection_members):
            connection_members = sort_connection_members(angle, "atomclass")
            angle_type = "-".join(
                [site.atom_type.atomclass for site in connection_members]
            )
        else:
            connection_members = sort_connection_members(angle, "name")
            angle_type = "-".join([site.name for site in connection_members])

        angle_types.append(angle_type)
        angle_groups.append(
            tuple(site_indexMap[site] + n_rigid for site in connection_members)
        )

    unique_angle_types = list(set(angle_types))
    type_to_id = {atype: i for i, atype in enumerate(unique_angle_types)}
    angle_typeids = [type_to_id[atype] for atype in angle_types]

    if has_hoomd and isinstance(snapshot, hoomd.Snapshot):
        snapshot.angles.types = unique_angle_types
        snapshot.angles.typeid[:] = angle_typeids
        snapshot.angles.group[:] = np.reshape(angle_groups, (-1, 3))
    elif isinstance(snapshot, gsd.hoomd.Frame):
        snapshot.angles.types = unique_angle_types
        snapshot.angles.typeid = angle_typeids
        snapshot.angles.group = np.reshape(angle_groups, (-1, 3))

    logger.info(f"{top.n_angles} angles detected")
    logger.info(f"{len(unique_angle_types)} unique angle types detected")


def _parse_dihedral_information(snapshot, top, site_indexMap, n_rigid=0):
    """Parse dihedral information from topology.

    Parameters
    ----------
    snapshot : gsd.hoomd.Frame or hoomd.Snapshot
        The target Snapshot object.
    top : gmso.Topology
        Topology object holding system information
    indexMap : Dict of site : index
        Preorganized hashable map for site indexes
    n_rigid : int
        The number of rigid bodies found in `_parse_particle_information()`
        Used to adjust dihedral group indices.

    """
    snapshot.dihedrals.N = top.n_dihedrals
    dihedral_groups = []
    dihedral_types = []

    for dihedral in top.dihedrals:
        if all(site.atom_type for site in dihedral.connection_members):
            connection_members = sort_connection_members(dihedral, "atomclass")
            dihedral_type = "-".join(
                [site.atom_type.atomclass for site in connection_members]
            )
        else:
            connection_members = sort_connection_members(dihedral, "name")
            dihedral_type = "-".join([site.name for site in connection_members])

        dihedral_types.append(dihedral_type)
        dihedral_groups.append(
            tuple(site_indexMap[site] + n_rigid for site in connection_members)
        )

    unique_dihedral_types = list(set(dihedral_types))
    type_to_id = {dtype: i for i, dtype in enumerate(unique_dihedral_types)}
    dihedral_typeids = [type_to_id[dtype] for dtype in dihedral_types]

    if has_hoomd and isinstance(snapshot, hoomd.Snapshot):
        snapshot.dihedrals.types = unique_dihedral_types
        snapshot.dihedrals.typeid[:] = dihedral_typeids
        snapshot.dihedrals.group[:] = np.reshape(dihedral_groups, (-1, 4))
    elif isinstance(snapshot, gsd.hoomd.Frame):
        snapshot.dihedrals.types = unique_dihedral_types
        snapshot.dihedrals.typeid = dihedral_typeids
        snapshot.dihedrals.group = np.reshape(dihedral_groups, (-1, 4))

    logger.info(f"{top.n_dihedrals} dihedrals detected")
    logger.info(f"{len(unique_dihedral_types)} unique dihedral types detected")


def _parse_improper_information(snapshot, top, site_indexMap, n_rigid=0):
    """Parse impropers information from topology.

    Parameters
    ----------
    snapshot : gsd.hoomd.Snaphot or hoomd.Snapshot
        The target Snapshot object.
    top : gmso.Topology
        Topology object holding system information
    indexMap : Dict of site : index
        Preorganized hashable map for site indexes
    n_rigid : int
        The number of rigid bodies found in `_parse_particle_information()`

    """
    snapshot.impropers.N = top.n_impropers
    improper_groups = []
    improper_types = []

    for improper in top.impropers:
        if all(site.atom_type for site in improper.connection_members):
            connection_members = sort_connection_members(improper, "atomclass")
            improper_type = "-".join(
                [site.atom_type.atomclass for site in connection_members]
            )
        else:
            connection_members = sort_connection_members(improper, "name")
            improper_type = "-".join([site.name for site in connection_members])

        improper_types.append(improper_type)
        improper_groups.append(
            tuple(site_indexMap[site] + n_rigid for site in connection_members)
        )

    unique_improper_types = list(set(improper_types))
    type_to_id = {itype: i for i, itype in enumerate(unique_improper_types)}
    improper_typeids = [type_to_id[itype] for itype in improper_types]

    if has_hoomd and isinstance(snapshot, hoomd.Snapshot):
        snapshot.impropers.types = unique_improper_types
        snapshot.impropers.typeid[0:] = improper_typeids
        snapshot.impropers.group[0:] = np.reshape(improper_groups, (-1, 4))
    elif isinstance(snapshot, gsd.hoomd.Frame):
        snapshot.impropers.types = unique_improper_types
        snapshot.impropers.typeid = improper_typeids
        snapshot.impropers.group = np.reshape(improper_groups, (-1, 4))

    logger.info(f"{top.n_impropers} impropers detected")
    logger.info(f"{len(unique_improper_types)} unique dihedral types detected")


def _prepare_box_information(top):
    """Prepare the box information for writing to gsd."""
    if allclose_units(
        top.box.angles, np.array([90, 90, 90]) * u.degree, rtol=1e-5, atol=1e-8
    ):
        logger.info("Orthorhombic box detected")
        lx, ly, lz = top.box.lengths
        xy, xz, yz = 0.0, 0.0, 0.0
    else:
        logger.info("Non-orthorhombic box detected")
        u_vectors = top.box.get_unit_vectors()
        lx, ly, lz = top.box.lengths
        xy = u_vectors[1][0]
        xz = u_vectors[2][0]
        yz = u_vectors[2][1]
    return lx, ly, lz, xy, xz, yz


def _validate_compatibility(top):
    """Check and sort all the potential objects in the topology."""
    from gmso.utils.compatibility import check_compatibility

    templates = PotentialTemplateLibrary()
    lennard_jones_potential = templates["LennardJonesPotential"]
    lennard_jones_0804_potential = templates["LennardJones0804Potential"]
    lennard_jones_1208_potential = templates["LennardJones1208Potential"]
    hoomd_buckingham_potential = templates["BuckinghamPotential"]
    mie_potential = templates["MiePotential"]
    harmonic_bond_potential = templates["HarmonicBondPotential"]
    fene_bond_potential = templates["HOOMDFENEWCABondPotential"]
    harmonic_angle_potential = templates["HarmonicAnglePotential"]
    periodic_torsion_potential = templates["PeriodicTorsionPotential"]
    hoomd_periodic_torsion_potential = templates["HOOMDPeriodicDihedralPotential"]
    harmonic_torsion_potential = templates["HarmonicTorsionPotential"]
    opls_torsion_potential = templates["OPLSTorsionPotential"]
    rb_torsion_potential = templates["RyckaertBellemansTorsionPotential"]
    dpd_force = templates["HOOMDDPDForce"]
    null_atom_potential = NullPotentialExpression()
    accepted_potentials = (
        lennard_jones_potential,
        lennard_jones_0804_potential,
        lennard_jones_1208_potential,
        hoomd_buckingham_potential,
        mie_potential,
        harmonic_bond_potential,
        fene_bond_potential,
        harmonic_angle_potential,
        periodic_torsion_potential,
        hoomd_periodic_torsion_potential,
        harmonic_torsion_potential,
        opls_torsion_potential,
        rb_torsion_potential,
        dpd_force,
        null_atom_potential,
    )
    potential_types = check_compatibility(top, accepted_potentials)
    return potential_types


def _parse_nonbonded_forces(
    top,
    r_cut,
    nlist,
    potential_types,
    potential_refs,
    pppm_kwargs,
    base_units,
    kT,
):
    """Parse nonbonded forces from topology.

    Parameters
    ----------
    top : gmso.Topology
        Topology object holding system information.
    r_cut : float
        Cut-off radius in simulation units
    nlist : hoomd.md.nlist.NeighborList or tuple or list
        neighborlist object to use for nonbonded forcefield. Can also be a list or tuple of neighborlists
        where the first neighborlist is used for nonbonded pair forces, and the second with coulombic forces.
    potential_types : dict
        Output from _validate_compatibility().
    potential_refs : dict
        Reference json potential from gmso.lib.potential_templates.
    pppm_kwargs : dict
        Keyword arguments to pass to hoomd.md.long_range.make_pppm_coulomb_forces().
    base_units : dict
        The dictionary holding base units (mass, length, and energy)
    kT : float
        The temperature used for setting hoomd.md.pair.DPD object
    """
    unique_atypes = set(top.atom_types(filter_by=PotentialFilters.UNIQUE_NAME_CLASS))
    unique_atypes = unique_atypes | set(
        {
            site.virtual_type.name: site.virtual_type for site in top.virtual_sites
        }.values()
    )

    # Grouping atomtype by group name
    groups = {}
    has_null_atypes = False
    for atype in unique_atypes:
        if isinstance(atype, VirtualType):
            atype.virtual_potential.name = atype.name
            group = potential_types[atype.virtual_potential]
            if group not in groups:
                groups[group] = [atype.virtual_potential]
            else:
                groups[group].append(atype.virtual_potential)
        else:
            group = potential_types[atype]
            if isinstance(group, NullPotentialExpression):
                has_null_atypes = True
                continue  # skip adding null atom_type expressions
            if group not in groups:
                groups[group] = [atype]
            else:
                groups[group].append(atype)

    # Perform units conversion based on the provided base_units
    for group, value in groups.items():
        expected_units_dim = potential_refs[group]["expected_parameters_dimensions"]
        groups[group] = convert_params_units(
            value,
            expected_units_dim,
            base_units,
        )

    atype_parsers = {
        "LennardJonesPotential": _parse_lj,
        "LennardJones0804Potential": _parse_lj0804,
        "LennardJones1208Potential": _parse_lj1208,
        "BuckinghamPotential": _parse_buckingham,
        "MiePotential": _parse_mie,
    }

    # Use Topology scaling factor to determine exclusion
    # TODO: Use molecule scaling factor
    nb_scalings, coulombic_scalings = top.scaling_factors
    if nlist is None:
        nlist_nb, nlist_coul = get_cell_nlist(top)
    elif isinstance(nlist, hoomd.md.nlist.NeighborList):
        nlist_nb = nlist
        nlist_coul = nlist
    elif isinstance(nlist, (tuple, list)):
        nlist_nb = nlist[0]
        nlist_coul = nlist[1]
    else:
        raise ValueError(
            "Incorrect values supplied for nlist. Should be of type hoomd.md.nlist"
        )

    nbonded_forces = []
    nbonded_forces.extend(
        _parse_coulombic(
            top=top,
            nlist=nlist_coul,
            scaling_factors=coulombic_scalings,
            resolution=pppm_kwargs["resolution"],
            order=pppm_kwargs["order"],
            r_cut=r_cut,
        )
    )
    # Pairtypes whose expression has an atom type parser are explicit parameters for
    # that pair, handled by that parser; any other expression gets its own force.
    # Pairtypes naming an atom type outside the topology are left out, so they
    # do not create a force that acts on nothing.
    explicit_pairs, standalone_pairtypes = {}, {}
    for pairtype in explicit_pair_types(
        top, {atype.name for atype in unique_atypes}
    ).values():
        pair_category = potential_types[pairtype]
        if pair_category in atype_parsers:
            explicit_pairs.setdefault(pair_category, []).append(pairtype)
        else:
            standalone_pairtypes.setdefault(pair_category, []).append(pairtype)

    for pair_category, value in explicit_pairs.items():
        expected_units_dim = potential_refs[pair_category][
            "expected_parameters_dimensions"
        ]
        explicit_pairs[pair_category] = {
            sort_by_types(pairtype): pairtype
            for pairtype in convert_params_units(value, expected_units_dim, base_units)
        }

    # Coulombic forces are pair forces too, but hoomd sets all of their type pairs.
    pair_force_start = len(nbonded_forces)

    # A pair with a pairtype belongs to that expression alone, so the others leave
    # it out instead of mixing it or asking for a pairtype of their own.
    all_explicit_pairs = (
        set().union(*explicit_pairs.values()) if explicit_pairs else set()
    )

    # An expression may come from the atom types, the pairtypes, or both.
    for group in sorted(groups.keys() | explicit_pairs.keys()):
        nbonded_forces.extend(
            atype_parsers[group](
                top=top,
                atypes=groups.get(group, []),
                combining_rule=top.combining_rule,
                r_cut=r_cut,
                nlist=nlist_nb,
                scaling_factors=nb_scalings,
                explicit_pairs=explicit_pairs.get(group, {}),
                all_explicit_pairs=all_explicit_pairs,
            )
        )

    pairtype_parsers = {
        "HOOMDDPDForce": _parse_dpd,
    }
    for pair_category, value in standalone_pairtypes.items():
        if pair_category not in pairtype_parsers:
            raise EngineIncompatibilityError(
                f"Pair potential '{pair_category}' in the topology {top} has no "
                "atom types of the same expression to override, and no parser of "
                "its own. Give the pair's atom types that expression, or use a "
                f"pair potential expression with a parser: {sorted(pairtype_parsers)}"
            )
        nbonded_forces.extend(
            pairtype_parsers[pair_category](
                top=top,
                pairtypes=value,
                r_cut=r_cut,
                nlist=nlist_nb,
                kT=kT,
            )
        )

    # An expression covers every pair of its own atom types, so one expression and
    # no bare atom types leaves nothing uncovered. Otherwise each force needs
    # parameters stating it does not act on the pairs it does not own.
    expressions = groups.keys() | explicit_pairs.keys() | standalone_pairtypes.keys()
    if len(expressions) > 1 or has_null_atypes:
        _set_uncovered_pairs(
            top,
            [
                force
                for force in nbonded_forces[pair_force_start:]
                if isinstance(force, hoomd.md.pair.Pair)
            ],
        )

    return nbonded_forces


def _particle_type_names(top):
    """Return the name of every particle type in the hoomd snapshot of a topology."""
    names = {
        site.name if site.atom_type is None else site.atom_type.name
        for site in top.sites
    }
    names |= {
        site.name if site.virtual_type is None else site.virtual_type.name
        for site in top.virtual_sites
    }
    names |= {
        site.molecule.name
        for site in top.sites
        if site.molecule and site.molecule.isrigid
    }
    return names


def _is_unset(force, pair):
    """Return whether a pair force is missing parameters for a type pair."""
    return any(value is RequiredArg for value in force.params[pair].values())


def _set_uncovered_pairs(top, pair_forces):
    """Give each pair force parameters for the type pairs it does not act on.

    Parameters
    ----------
    pair_forces : list of hoomd.md.pair.Pair
        The nonbonded pair forces built from the topology's expressions.

    Raises
    ------
    EngineIncompatibilityError
        If a type pair is left unset by every force, or if a force has no entry
        in OFF_PARAMETERS.
    """
    all_pairs = sorted(
        itertools.combinations_with_replacement(sorted(_particle_type_names(top)), 2)
    )
    # Rigid body centers are not interaction sites, so no expression sets them.
    rigid_types = {
        site.molecule.name
        for site in top.sites
        if site.molecule and site.molecule.isrigid
    }
    missing = [
        pair
        for pair in all_pairs
        if not rigid_types.intersection(pair)
        and all(_is_unset(force, pair) for force in pair_forces)
    ]
    if missing:
        raise EngineIncompatibilityError(
            f"No expression in the topology {top} defines parameters for the type "
            f"pairs {missing}. Give those atom types parameters of one of the "
            "expressions in use, or add a PairPotentialType for each pair."
        )

    for force in pair_forces:
        class_name = type(force).__name__
        if class_name not in OFF_PARAMETERS:
            raise EngineIncompatibilityError(
                f"Pair force {class_name} in the topology {top} cannot be combined "
                "with another pair expression, because it has no parameters defined "
                "for the pairs it does not act on."
            )
        for pair in all_pairs:
            if _is_unset(force, pair):
                force.params[pair] = dict(OFF_PARAMETERS[class_name])
                force.r_cut[pair] = 0


def _parse_coulombic(
    top,
    nlist,
    scaling_factors,
    resolution,
    order,
    r_cut,
):
    """Parse coulombic forces."""
    charge_groups = any(site.charge.to_value(u.elementary_charge) for site in top.sites)
    if not charge_groups:
        logger.info("No charged group detected, skipping electrostatics.")
        return []
    else:
        coulombic = hoomd.md.long_range.pppm.make_pppm_coulomb_forces(
            nlist=nlist, resolution=resolution, order=order, r_cut=r_cut
        )
    if not np.any(scaling_factors):
        return [*coulombic]  # return early
    # Handle 1-2, 1-3, and 1-4 scaling
    # TODO: Figure out a more general way to do this and handle molecule scaling factors
    special_coulombic = hoomd.md.special_pair.Coulomb()

    # Use same method as to_hoomd_snapshot to generate pairs list
    pairs_dict = generate_pairs_lists(top)
    for i, pair_type in enumerate(pairs_dict):
        if not scaling_factors[i] in (0, 1) and pairs_dict[pair_type]:
            for pair in pairs_dict[pair_type]:
                pair_name = "-".join(
                    sorted([pair[0].atom_type.name, pair[1].atom_type.name])
                )
                special_coulombic.params[pair_name] = {"alpha": scaling_factors[i]}
                special_coulombic.r_cut[pair_name] = r_cut
    # remove special_coulombic if necessary
    if len(list(special_coulombic.params.keys())) == 0:
        return [*coulombic]
    return [*coulombic, special_coulombic]


def _parse_dpd(top, pairtypes, r_cut, nlist, kT):
    if not isinstance(kT, (float, int)):
        raise EngineIncompatibilityError(
            f"kT must be set to use 'HOOMDDPDForce' in the topology {top}"
        )
    dpd_force = hoomd.md.pair.DPD(nlist=nlist, kT=kT, default_r_cut=r_cut)
    for pair_potential in pairtypes:
        pairs = sort_by_types(pair_potential)
        dpd_force.params[tuple(pairs)] = {
            "A": pair_potential.parameters["A"],
            "gamma": pair_potential.parameters["γ"],
        }
        dynamic_rcut = pair_potential.parameters.get("r_cut")
        if dynamic_rcut:
            dpd_force.r_cut[tuple(pairs)] = dynamic_rcut
        else:
            dpd_force.r_cut[tuple(pairs)] = r_cut

    return [dpd_force]


def _mix_sigma_epsilon(pairs, combining_rule):
    """Return the combined sigma and epsilon of two atom types, as bare floats."""
    sigma, epsilon = mix_sigma_epsilon(pairs, combining_rule)
    return sigma.value, epsilon.value


def _set_rigid_body_pairs(force, top, atypes, r_cut):
    """Give a pair force no-force parameters for every rigid body center pair.

    A rigid body center is a particle type but not an interaction site, so no
    expression parameterizes its pairs. Does nothing without rigid bodies.
    """
    rigid_names = {
        site.molecule.name
        for site in top.sites
        if site.molecule and site.molecule.isrigid
    }
    if not rigid_names:
        return
    off_parameters = OFF_PARAMETERS[type(force).__name__]
    type_names = [atype.name for atype in atypes] + sorted(rigid_names)
    for rigid_name in sorted(rigid_names):
        for type_name in type_names:
            pair = tuple(sorted([rigid_name, type_name]))
            force.params[pair] = dict(off_parameters)
            force.r_cut[pair] = r_cut


def _mixed_and_explicit_pairs(atypes_by_name, explicit_pairs, other_expression_pairs):
    """Return every type pair an expression parameterizes, mixed or explicit."""
    mixed_pairs = {
        tuple(sorted(names))
        for names in itertools.combinations_with_replacement(atypes_by_name, 2)
    }
    return sorted((mixed_pairs | set(explicit_pairs)) - other_expression_pairs)


def _parse_lj(
    top,
    atypes,
    combining_rule,
    r_cut,
    nlist,
    scaling_factors,
    explicit_pairs=None,
    all_explicit_pairs=frozenset(),
):
    """Parse LJ forces and special pairs LJ forces."""
    lj = hoomd.md.pair.LJ(nlist=nlist)
    explicit_pairs = explicit_pairs or {}
    other_expression_pairs = set(all_explicit_pairs) - set(explicit_pairs)
    atypes_by_name = {atype.name: atype for atype in atypes}
    calculated_params = {}
    # A pair is mixed from the atom types unless a pairtype states it explicitly.
    # An explicit pair may name a type that has no atom type parameters at all.
    for type_name in _mixed_and_explicit_pairs(
        atypes_by_name, explicit_pairs, other_expression_pairs
    ):
        explicit = explicit_pairs.get(type_name)
        if explicit:
            comb_sigma = explicit.parameters["sigma"].value
            comb_epsilon = explicit.parameters["epsilon"].value
        else:
            comb_sigma, comb_epsilon = _mix_sigma_epsilon(
                [atypes_by_name[name] for name in type_name], combining_rule
            )

        calculated_params[type_name] = {
            "sigma": comb_sigma,
            "epsilon": comb_epsilon,
        }
        lj.params[type_name] = calculated_params[type_name]
        lj.r_cut[type_name] = r_cut

    _set_rigid_body_pairs(lj, top, atypes, r_cut)

    # TODO: handle per-molecule scaling factors
    if not np.any(scaling_factors):
        return [lj]
    special_lj = hoomd.md.special_pair.LJ()

    pairs_dict = generate_pairs_lists(top)
    for i, pair_type in enumerate(pairs_dict):
        # NOTE: special pairs cannot use tuple keys, must use a string
        if not scaling_factors[i] in (0, 1) and pairs_dict[pair_type]:
            for pair in pairs_dict[pair_type]:
                pair_name = tuple(sorted([x.atom_type.name for x in pair]))
                # Only pairs this LJ force parameterizes, mixed or explicit
                if pair_name not in calculated_params:
                    continue
                adjscale = scaling_factors[i]
                scaled_epsilon = adjscale * calculated_params[pair_name]["epsilon"]
                sigma = calculated_params[pair_name]["sigma"]
                special_lj.params["-".join(pair_name)] = {
                    "sigma": sigma,
                    "epsilon": scaled_epsilon,
                }
                special_lj.r_cut["-".join(pair_name)] = r_cut
    # remove special_lj if necessary
    if len(list(special_lj.params.keys())) == 0:
        return [lj]

    # hoomd requires parameters for every pair type in the snapshot, so the
    # remaining pair types contribute no force
    set_pairs = set(special_lj.params.keys())
    nb_scalings, coulombic_scalings = top.scaling_factors
    for i, pair_type in enumerate(("pairs12", "pairs13", "pairs14")):
        if not (nb_scalings[i] or coulombic_scalings[i]):
            continue
        for pair in pairs_dict[pair_type]:
            pair_name = "-".join(sorted([x.atom_type.name for x in pair]))
            if pair_name not in set_pairs:
                special_lj.params[pair_name] = {"sigma": 0.0, "epsilon": 0.0}
                special_lj.r_cut[pair_name] = 0
                set_pairs.add(pair_name)

    return [lj, special_lj]


def _warn_unscalable(top, scaling_factors, force, class_name):
    """Warn when pairs of a force that cannot scale them are scaled.

    Only fractional factors matter: a factor of 0 excludes the pair as intended,
    and a factor of 1 leaves it in the neighborlist.
    """
    fractional = [factor not in (0, 1) for factor in scaling_factors]
    # Without bonds there are no 1-2, 1-3 or 1-4 pairs to scale
    if not any(fractional) or not top.n_bonds:
        return
    force_pairs = {tuple(sorted(type_name)) for type_name in force.params}
    scaled_pairs = set()
    for is_fractional, pairs in zip(fractional, generate_pairs_lists(top).values()):
        if not is_fractional:
            continue
        for pair in pairs:
            type_name = tuple(sorted(site.atom_type.name for site in pair))
            if type_name in force_pairs:
                scaled_pairs.add(type_name)
    if scaled_pairs:
        logger.warning(
            f"Scaling factors {scaling_factors} exclude the bonded pairs of types "
            f"{sorted(scaled_pairs)} from the shared neighborlist, and hoomd has no "
            f"special pair force for {class_name} to add them back scaled, so they "
            f"contribute no {class_name} force. Assign a different nlist to the force "
            "to change this."
        )


def _parse_buckingham(
    top,
    atypes,
    combining_rule,
    r_cut,
    nlist,
    scaling_factors,
    explicit_pairs=None,
    all_explicit_pairs=frozenset(),
):
    """Parse Buckingham forces."""
    buckingham = hoomd.md.pair.Buckingham(nlist=nlist)
    explicit_pairs = explicit_pairs or {}
    other_expression_pairs = set(all_explicit_pairs) - set(explicit_pairs)
    atypes_by_name = {atype.name: atype for atype in atypes}

    # Buckingham parameters are not combined, so the atom types only give the
    # pair of a type with itself.
    cross_pairs = {
        tuple(sorted(names)) for names in itertools.combinations(atypes_by_name, 2)
    }
    missing = sorted(cross_pairs - set(explicit_pairs) - other_expression_pairs)
    if missing:
        raise EngineIncompatibilityError(
            f"Buckingham parameters are not combined, so the cross pairs {missing} "
            f"in the topology {top} each need a Buckingham PairPotentialType."
        )

    diagonal_pairs = {(name, name) for name in atypes_by_name}
    for type_name in sorted(
        (diagonal_pairs | set(explicit_pairs)) - other_expression_pairs
    ):
        source = explicit_pairs.get(type_name) or atypes_by_name[type_name[0]]
        buckingham.params[type_name] = {
            key: source.parameters[key].value for key in ("A", "rho", "C")
        }
        buckingham.r_cut[type_name] = r_cut

    _warn_unscalable(top, scaling_factors, buckingham, "Buckingham")
    _set_rigid_body_pairs(buckingham, top, atypes, r_cut)

    return [buckingham]


def _parse_lj0804(
    top,
    atypes,
    combining_rule,
    r_cut,
    nlist,
    scaling_factors,
    explicit_pairs=None,
    all_explicit_pairs=frozenset(),
):
    """Parse Lennard-Jones 8-4 forces."""
    lj0804 = hoomd.md.pair.LJ0804(nlist=nlist)
    explicit_pairs = explicit_pairs or {}
    other_expression_pairs = set(all_explicit_pairs) - set(explicit_pairs)
    atypes_by_name = {atype.name: atype for atype in atypes}

    for type_name in _mixed_and_explicit_pairs(
        atypes_by_name, explicit_pairs, other_expression_pairs
    ):
        explicit = explicit_pairs.get(type_name)
        if explicit:
            comb_sigma = explicit.parameters["sigma"].value
            comb_epsilon = explicit.parameters["epsilon"].value
        else:
            comb_sigma, comb_epsilon = _mix_sigma_epsilon(
                [atypes_by_name[name] for name in type_name], combining_rule
            )
        lj0804.params[type_name] = {"sigma": comb_sigma, "epsilon": comb_epsilon}
        lj0804.r_cut[type_name] = r_cut

    _warn_unscalable(top, scaling_factors, lj0804, "LJ0804")
    _set_rigid_body_pairs(lj0804, top, atypes, r_cut)

    return [lj0804]


def _parse_lj1208(
    top,
    atypes,
    combining_rule,
    r_cut,
    nlist,
    scaling_factors,
    explicit_pairs=None,
    all_explicit_pairs=frozenset(),
):
    """Parse Lennard-Jones 12-8 forces."""
    lj1208 = hoomd.md.pair.LJ1208(nlist=nlist)
    explicit_pairs = explicit_pairs or {}
    other_expression_pairs = set(all_explicit_pairs) - set(explicit_pairs)
    atypes_by_name = {atype.name: atype for atype in atypes}

    for type_name in _mixed_and_explicit_pairs(
        atypes_by_name, explicit_pairs, other_expression_pairs
    ):
        explicit = explicit_pairs.get(type_name)
        if explicit:
            comb_sigma = explicit.parameters["sigma"].value
            comb_epsilon = explicit.parameters["epsilon"].value
        else:
            comb_sigma, comb_epsilon = _mix_sigma_epsilon(
                [atypes_by_name[name] for name in type_name], combining_rule
            )
        lj1208.params[type_name] = {"sigma": comb_sigma, "epsilon": comb_epsilon}
        lj1208.r_cut[type_name] = r_cut

    _warn_unscalable(top, scaling_factors, lj1208, "LJ1208")
    _set_rigid_body_pairs(lj1208, top, atypes, r_cut)

    return [lj1208]


def _parse_mie(
    top,
    atypes,
    combining_rule,
    r_cut,
    nlist,
    scaling_factors,
    explicit_pairs=None,
    all_explicit_pairs=frozenset(),
):
    """Parse Mie forces."""
    mie = hoomd.md.pair.Mie(nlist=nlist)
    explicit_pairs = explicit_pairs or {}
    other_expression_pairs = set(all_explicit_pairs) - set(explicit_pairs)
    atypes_by_name = {atype.name: atype for atype in atypes}

    for type_name in _mixed_and_explicit_pairs(
        atypes_by_name, explicit_pairs, other_expression_pairs
    ):
        explicit = explicit_pairs.get(type_name)
        if explicit:
            parameters = {
                key: explicit.parameters[key].value
                for key in ("epsilon", "sigma", "n", "m")
            }
        else:
            pairs = [atypes_by_name[name] for name in type_name]
            exponents = {}
            for key in ("n", "m"):
                values = [pair.parameters[key].value for pair in pairs]
                if values[0] != values[1]:
                    raise EngineIncompatibilityError(
                        f"Mie exponents are not combined, so the pair {type_name} in "
                        f"the topology {top} needs a Mie PairPotentialType. Its atom "
                        f"types give {key} as {values[0]} and {values[1]}."
                    )
                exponents[key] = values[0]
            sigma, epsilon = _mix_sigma_epsilon(pairs, combining_rule)
            parameters = {"epsilon": epsilon, "sigma": sigma, **exponents}
        mie.params[type_name] = parameters
        mie.r_cut[type_name] = r_cut

    _warn_unscalable(top, scaling_factors, mie, "Mie")
    _set_rigid_body_pairs(mie, top, atypes, r_cut)

    return [mie]


def _parse_bond_forces(
    top,
    potential_types,
    potential_refs,
    base_units,
):
    """Parse bond forces from topology.

    Parameters
    ----------
    top : gmso.Topology
        Topology object holding system information
    potential_types : dict
        Output from _validate_compatibility().
    potential_refs : dict
        Reference json potential from gmso.lib.potential_templates.
    base_units : dict
        The dictionary holding base units (mass, length, and energy)
    """
    unique_btypes = top.bond_types(filter_by=PotentialFilters.UNIQUE_NAME_CLASS)
    groups = {}
    for btype in unique_btypes:
        group = potential_types[btype]
        if group not in groups:
            groups[group] = [btype]
        else:
            groups[group].append(btype)

    for group, value in groups.items():
        expected_units_dim = potential_refs[group]["expected_parameters_dimensions"]
        groups[group] = convert_params_units(
            value,
            expected_units_dim,
            base_units,
        )

    btype_group_map = {
        "HarmonicBondPotential": {
            "container": hoomd.md.bond.Harmonic,
            "parser": _parse_harmonic_bond,
        },
        "HOOMDFENEWCABondPotential": {
            "container": hoomd.md.bond.FENEWCA,
            "parser": _parse_fene_bond,
        },
    }
    bond_forces = []
    for group, value in groups.items():
        bond_forces.append(
            btype_group_map[group]["parser"](
                container=btype_group_map[group]["container"](),
                btypes=value,
            )
        )
    return bond_forces


def _parse_harmonic_bond(
    container,
    btypes,
):
    for btype in btypes:
        members = sort_by_classes(btype)
        # If wild card in class, sort by types instead
        if "*" in members:
            members = sort_by_types(btype)
        container.params["-".join(members)] = {
            "k": btype.parameters["k"],
            "r0": btype.parameters["r_eq"],
        }
    return container


def _parse_fene_bond(
    container,
    btypes,
):
    for btype in btypes:
        members = sort_by_classes(btype)
        # If wild card in class, sort by types instead
        if "*" in members:
            members = sort_by_types(btype)
        container.params["-".join(members)] = {
            key: btype.parameters.get(key, 0.0)  # defaults to 0 if no sigma or epsilon
            for key in ["k", "r0", "epsilon", "sigma", "delta"]
        }
    return container


def _parse_angle_forces(
    top,
    potential_types,
    potential_refs,
    base_units,
):
    """Parse angle forces from topology.

    Parameters
    ----------
    top : gmso.Topology
        Topology object holding system information
    potential_types : dict
        Output from _validate_compatibility().
    potential_refs : dict
        Reference json potential from gmso.lib.potential_templates.
    base_units : dict
        The dictionary holding base units (mass, length, and energy)
    """
    unique_agtypes = top.angle_types(filter_by=PotentialFilters.UNIQUE_NAME_CLASS)
    groups = {}
    for agtype in unique_agtypes:
        group = potential_types[agtype]
        if group not in groups:
            groups[group] = [agtype]
        else:
            groups[group].append(agtype)

    for group, value in groups.items():
        expected_units_dim = potential_refs[group]["expected_parameters_dimensions"]
        groups[group] = convert_params_units(
            value,
            expected_units_dim,
            base_units,
        )

    agtype_group_map = {
        "HarmonicAnglePotential": {
            "container": hoomd.md.angle.Harmonic,
            "parser": _parse_harmonic_angle,
        },
    }
    angle_forces = []
    for group, value in groups.items():
        angle_forces.append(
            agtype_group_map[group]["parser"](
                container=agtype_group_map[group]["container"](),
                agtypes=value,
            )
        )
    return angle_forces


def _parse_harmonic_angle(
    container,
    agtypes,
):
    for agtype in agtypes:
        members = sort_by_classes(agtype)
        # If wild card in class, sort by types instead
        if "*" in members:
            members = sort_by_types(agtype)
        container.params["-".join(members)] = {
            "k": agtype.parameters["k"],
            "t0": agtype.parameters["theta_eq"],
        }
    return container


def _parse_dihedral_forces(
    top,
    potential_types,
    potential_refs,
    base_units,
):
    """Parse dihedral forces from topology.

    Parameters
    ----------
    top : gmso.Topology
        Topology object holding system information
    potential_types : dict
        Output from _validate_compatibility().
    potential_refs : dict
        Reference json potential from gmso.lib.potential_templates.
    base_units : dict
        The dictionary holding base units (mass, length, and energy)
    """
    unique_dihedrals = {}
    for dihedral in top.dihedrals:
        unique_members = tuple(
            [site.atom_type.atomclass for site in dihedral.connection_members]
        )
        unique_dihedrals[unique_members] = dihedral
    groups = {}
    for dihedral in unique_dihedrals.values():
        group = potential_types[dihedral.dihedral_type]
        if group not in groups:
            groups[group] = [dihedral]
        else:
            groups[group].append(dihedral)

    expected_unitsDict = {}
    for group in groups:
        expected_unitsDict[group] = potential_refs[group][
            "expected_parameters_dimensions"
        ]
    dtype_group_map = {
        "OPLSTorsionPotential": {
            "container": hoomd.md.dihedral.OPLS,
            "parser": _parse_opls_dihedral,
        },
        "RyckaertBellemansTorsionPotential": {
            "container": hoomd.md.dihedral.OPLS,  # RBTorsion will converted to OPLS
            "parser": _parse_rb_dihedral,
        },
    }

    if float(f"{hoomd_version[0]}.{hoomd_version[1]}") >= 4.5:
        dtype_group_map["PeriodicTorsionPotential"] = {
            "container": hoomd.md.dihedral.Periodic,
            "parser": _parse_periodic_dihedral,
        }

    else:  # Hoomd < 4.5
        dtype_group_map["PeriodicTorsionPotential"] = {
            "container": hoomd.md.dihedral.Harmonic,
            "parser": _parse_periodic_dihedral,
        }
        dtype_group_map["HOOMDPeriodicDihedralPotential"] = {
            "container": hoomd.md.dihedral.Harmonic,
            "parser": _parse_hoomd_periodic_dihedral,
        }

    dihedral_forces = []
    for group, value in groups.items():
        container = dtype_group_map[group]["container"]
        if isinstance(container(), hoomd.md.dihedral.OPLS):
            dihedral_forces.append(
                dtype_group_map[group]["parser"](
                    container=container(),
                    dihedrals=value,
                    expected_units_dim=expected_unitsDict[group],
                    base_units=base_units,
                )
            )
        elif isinstance(container(), hoomd.md.dihedral.Periodic):
            dihedral_forces.extend(
                dtype_group_map[group]["parser"](
                    container=dtype_group_map[group]["container"](),
                    dihedrals=value,
                    expected_units_dim=expected_unitsDict[group],
                    base_units=base_units,
                )
            )
    return dihedral_forces


def _parse_periodic_dihedral(container, dihedrals, expected_units_dim, base_units):
    containersList = []
    for _ in range(5):
        containersList.append(copy.deepcopy(container))
    for dihedral in dihedrals:
        dtype = dihedral.dihedral_type
        dtype = _convert_single_param_units(dtype, expected_units_dim, base_units)
        member_sites = sort_connection_members(dihedral, "atomclass")
        member_classes = [site.atom_type.atomclass for site in member_sites]
        if isinstance(dtype.parameters["k"], u.array.unyt_quantity):
            containersList[0].params["-".join(member_classes)] = {
                "k": dtype.parameters["k"].to_value() * 2,  # convert to K/2 form
                "d": 1,
                "n": dtype.parameters["n"].to_value(),
                "phi0": dtype.parameters["phi_eq"].to_value(),
            }
        elif isinstance(dtype.parameters["k"], u.array.unyt_array):
            paramsLen = len(dtype.parameters["k"])
            for nIndex in range(paramsLen):
                containersList[nIndex].params["-".join(member_classes)] = {
                    "k": dtype.parameters["k"].to_value()[nIndex] * 2,
                    "d": 1,
                    "n": dtype.parameters["n"].to_value()[nIndex],
                    "phi0": dtype.parameters["phi_eq"].to_value()[nIndex],
                }
    filled_containersList = []
    for i in range(5):  # take only periodic terms that have parameters
        if len(tuple(containersList[i].params.keys())) == 0:
            continue
        # add in extra parameters
        for key in containersList[0].params:
            if key not in tuple(containersList[i].params.keys()):
                containersList[i].params[key] = {
                    "k": 0,
                    "d": 1,
                    "n": 0,
                    "phi0": 0,
                }
        filled_containersList.append(containersList[i])
    return filled_containersList


def _parse_hoomd_periodic_dihedral(
    container, dihedrals, expected_units_dim, base_units
):
    containersList = []
    for _ in range(5):
        containersList.append(copy.deepcopy(container))
    for dihedral in dihedrals:
        dtype = dihedral.dihedral_type
        dtype = _convert_single_param_units(dtype, expected_units_dim, base_units)
        member_sites = sort_connection_members(dihedral, "atomclass")
        member_classes = [site.atom_type.atomclass for site in member_sites]
        if isinstance(dtype.parameters["k"], u.array.unyt_quantity):
            containersList[0].params["-".join(member_classes)] = {
                "k": dtype.parameters["k"].to_value(),
                "d": dtype.parameters["k"].to_value(),
                "n": dtype.parameters["n"].to_value(),
                "phi0": dtype.parameters["phi_eq"].to_value(),
            }
        elif isinstance(dtype.parameters["k"], u.array.unyt_array):
            paramsLen = len(dtype.parameters["k"])
            for nIndex in range(paramsLen):
                containersList[nIndex].params["-".join(member_classes)] = {
                    "k": dtype.parameters["k"].to_value()[nIndex],
                    "d": dtype.parameters["k"].to_value()[nIndex],
                    "n": dtype.parameters["n"].to_value()[nIndex],
                    "phi0": dtype.parameters["phi_eq"].to_value()[nIndex],
                }
    filled_containersList = []
    for i in range(5):  # take only periodic terms that have parameters
        if len(tuple(containersList[i].params.keys())) == 0:
            continue
        # add in extra parameters
        for key in containersList[0].params:
            if key not in tuple(containersList[i].params.keys()):
                containersList[i].params[key] = {
                    "k": 0,
                    "d": 1,
                    "n": 0,
                    "phi0": 0,
                }
        filled_containersList.append(containersList[i])
    return filled_containersList


def _parse_opls_dihedral(container, dihedrals, expected_units_dim, base_units):
    for dihedral in dihedrals:
        dtype = dihedral.dihedral_type
        dtype = _convert_single_param_units(dtype, expected_units_dim, base_units)
        # TODO: The range of ks is mismatched (GMSO go from k0 to k5)
        # May need to do a check that k0 == k5 == 0 or raise a warning
        member_sites = sort_connection_members(dihedral, "atomclass")
        member_classes = [site.atom_type.atomclass for site in member_sites]
        container.params["-".join(member_classes)] = {
            "k1": dtype.parameters["k1"],
            "k2": dtype.parameters["k2"],
            "k3": dtype.parameters["k3"],
            "k4": dtype.parameters["k4"],
        }
    return container


def _parse_rb_dihedral(container, dihedrals, expected_units_dim, base_units):
    logger.info(
        "RyckaertBellemansTorsionPotential will be converted to OPLSTorsionPotential."
    )
    for dihedral in dihedrals:
        dtype = dihedral.dihedral_type
        dtype = _convert_single_param_units(dtype, expected_units_dim, base_units)
        opls = convert_ryckaert_to_opls(dtype)
        member_sites = sort_connection_members(dihedral, "atomclass")
        member_classes = [site.atom_type.atomclass for site in member_sites]
        # TODO: The range of ks is mismatched (GMSO go from k0 to k5)
        # May need to do a check that k0 == k5 == 0 or raise a warning
        container.params["-".join(member_classes)] = {
            "k1": opls.parameters["k1"],
            "k2": opls.parameters["k2"],
            "k3": opls.parameters["k3"],
            "k4": opls.parameters["k4"],
        }
    return container


def _parse_improper_forces(
    top,
    potential_types,
    potential_refs,
    base_units,
):
    """Parse improper forces from topology.

    Parameters
    ----------
    top : gmso.Topology
        Topology object holding system information
    potential_types : dict
        Output from _validate_compatibility().
    potential_refs : dict
        Reference json potential from gmso.lib.potential_templates.
    base_units : dict
        The dictionary holding base units (mass, length, and energy)
    """
    unique_dtypes = top.improper_types(filter_by=PotentialFilters.UNIQUE_NAME_CLASS)
    groups = {}
    for itype in unique_dtypes:
        group = potential_types[itype]
        if group not in groups:
            groups[group] = [itype]
        else:
            groups[group].append(itype)

    for group, item in groups.items():
        expected_units_dim = potential_refs[group]["expected_parameters_dimensions"]
        groups[group] = convert_params_units(
            item,
            expected_units_dim,
            base_units,
        )

    if float(f"{hoomd_version[0]}.{hoomd_version[1]}") >= 4.5:
        itype_group_map = {
            "HarmonicImproperPotential": {
                "container": hoomd.md.improper.Harmonic,
                "parser": _parse_harmonic_improper,
            },
            "PeriodicTorsionPotential": {
                "container": hoomd.md.improper.Periodic,
                "parser": _parse_periodic_improper,
            },
            "HOOMDPeriodicDihedralPotential": {
                "container": hoomd.md.improper.Periodic,
                "parser": _parse_hoomd_periodic_improper,
            },
        }
    else:
        itype_group_map = {
            "HarmonicImproperPotential": {
                "container": hoomd.md.improper.Harmonic,
                "parser": _parse_harmonic_improper,
            },
        }

    improper_forces = []
    for group, value in groups.items():
        improper_forces.append(
            itype_group_map[group]["parser"](
                container=itype_group_map[group]["container"](),
                itypes=value,
            )
        )
    return improper_forces


def _parse_harmonic_improper(
    container,
    itypes,
):
    for itype in itypes:
        members = sort_by_classes(itype)
        # If wild card in class, sort by types instead
        if "*" in members:
            members = sort_by_types(itype)
        container.params["-".join(members)] = {
            "k": float(itype.parameters["k"].flatten()[0].to_value()),
            "chi0": float(itype.parameters["phi_eq"].flatten()[0].to_value()),
        }
    return container


def _parse_periodic_improper(
    container,
    itypes,
):
    for itype in itypes:
        members = sort_by_classes(itype)
        # If wild card in class, sort by types instead
        if "*" in members:
            members = sort_by_types(itype)
        container.params["-".join(members)] = {
            "k": float(itype.parameters["k"].flatten()[0].to_value())
            * 2,  # convert to k/2
            "chi0": float(itype.parameters["phi_eq"].flatten()[0].to_value()),
            "n": int(itype.parameters["n"].flatten()[0].to_value()),
            "d": float(itype.parameters["d"].flatten()[0].to_value())
            if "d" in itype.parameters
            else 1.0,
        }
    return container


def _parse_hoomd_periodic_improper(
    container,
    itypes,
):
    for itype in itypes:
        members = sort_by_classes(itype)
        # If wild card in class, sort by types instead
        if "*" in members:
            members = sort_by_types(itype)
        container.params["-".join(members)] = {
            "k": float(itype.parameters["k"].flatten()[0].to_value()),
            "chi0": float(itype.parameters["phi0"].flatten()[0].to_value()),
            "n": int(itype.parameters["n"].flatten()[0].to_value()),
            "d": float(itype.parameters["d"].flatten()[0].to_value())
            if "d" in itype.parameters
            else None,
        }
    return container


def _validate_base_units(base_units, top, auto_scale):
    """Validate the provided base units, infer units (based on top's positions and masses) if none is provided."""
    if base_units and auto_scale:
        logger.info(
            "Both base_units and auto_scale are provided, auto_scale will take precedent."
        )

    base_units = copy.deepcopy(base_units)
    ref = {
        "energy": u.dimensions.energy,
        "length": u.dimensions.length,
        "mass": u.dimensions.mass,
    }
    unit_systems = {"MD": MD_UNITS, "AKMA": AKMA_UNITS}

    if auto_scale:
        base_units = _infer_units(top)

        # Refer masses from sites' masses
        masses = [site.mass.to(base_units["mass"]) for site in top.sites]
        if masses:
            base_units["mass"] = max(masses)

        # Refer lengths and energies from the largest sigma and epsilon
        if not top.atom_types:
            base_units["length"] = 1 * base_units["length"]
            base_units["energy"] = 1 * base_units["energy"]
        else:
            potentials = lj_reference_potentials(top)
            if not potentials:
                raise ValueError(
                    "auto_scale takes the reference length and energy from the "
                    "largest sigma and epsilon, which is only defined when every "
                    "nonbonded expression of the topology "
                    f"{top} is Lennard-Jones 12-6, 8-4, 12-8 or Mie. Provide the "
                    "reference values with "
                    "base_units={'length': ..., 'energy': ..., 'mass': ...} and "
                    "auto_scale=False instead."
                )
            base_units["length"] = max(
                x.parameters["sigma"].to(base_units["length"]) for x in potentials
            )
            base_units["energy"] = max(
                x.parameters["epsilon"].to(base_units["energy"]) for x in potentials
            )

    elif isinstance(base_units, str):
        base_units = unit_systems[base_units]
    elif isinstance(base_units, dict):
        for key in base_units:
            if key not in ["energy", "mass", "length"]:
                logger.info(
                    "Only base unit will be used during the conversion "
                    "i.e., energy, mass, and length, other units provided "
                    "will not be considered."
                )
            msg = "{key} is in wrong unit dimension"
            if isinstance(base_units[key], u.Unit):
                assert base_units[key].dimensions == ref[key], msg
                base_units[key] = 1 * base_units[key]
            elif isinstance(base_units[key], u.array.unyt_quantity):
                assert base_units[key].units.dimensions == ref[key], msg
            else:
                raise TypeError(
                    f"Base unit of {key} must be of type u.Unit or u.unyt_quantity."
                )

        missing = []
        for base in ["energy", "mass", "length"]:
            if base not in base_units:
                missing.append(base)
        if missing:
            raise ValueError(f"base_units is not fully provided, missing {missing}")
    else:
        base_units = _infer_units(top)
        for key in base_units:
            if isinstance(base_units[key], u.Unit):
                base_units[key] = 1 * base_units[key]
        logger.warning(
            "Neither base_units or auto_scale is provided, "
            f"so default units of {base_units} are inferred."
        )
    # Add angle unit (since HOOMD will use radian across the board)
    base_units["angle"] = 1 * u.radian
    # add dimensionless handling
    base_units["dimensionless"] = 1 * u.dimensionless

    return base_units


def _infer_units(top):
    """Try to infer unit from topology."""
    mass_unit = u.unyt_array([site.mass for site in top.sites]).units
    length_unit = u.unyt_array([site.position for site in top.sites]).units

    if length_unit == u.angstrom:
        energy_unit = u.kcal / u.mol
    elif length_unit == u.nm:
        energy_unit = u.kJ / u.mol
    else:
        raise ValueError(f"Cannot infer energy unit from {length_unit}")

    return {"length": length_unit, "energy": energy_unit, "mass": mass_unit}


def _convert_single_param_units(
    potential,
    expected_units_dim,
    base_units,
):
    """Convert parameters' units in the potential to that specified in the base_units."""
    converted_params = {}
    for parameter in potential.parameters:
        unit_dim = expected_units_dim[parameter]
        ind_units = re.sub("[^a-zA-Z]+", " ", unit_dim).split()
        for unit in ind_units:
            unit_dim = unit_dim.replace(
                unit,
                f"({base_units[unit].value!s} * {base_units[unit].units!s})",
            )

        converted_params[parameter] = potential.parameters[parameter].to(unit_dim)
    potential.parameters = converted_params
    return potential


def _organize_generate_topology_molecule_info(top):
    """Generate a dictionary of unique molecules by tag."""
    moleculeDict = {}
    indexMap = {}
    uniqueMoleculeODict = OrderedDict()
    last_molecule = None

    def _safe_number(molecule):
        """Treat molecule number -1 (unknown) as 0 (single instance)."""
        return max(molecule.number, 0)

    # Group sites in one pass while preserving first-seen molecule order from top.sites.
    from gmso.abc.abstract_site import Molecule

    default_molecule = Molecule(name="", number=0)
    sites_by_molecule = {}
    has_rigid = False
    for site in top.sites:
        molecule = site.molecule if site.molecule is not None else default_molecule
        if molecule.isrigid:
            has_rigid = True
        mol_sites = sites_by_molecule.get(molecule)
        if mol_sites is None:
            if molecule.name not in moleculeDict:
                if last_molecule is not None:
                    uniqueMoleculeODict[molecule.name] = (
                        uniqueMoleculeODict[last_molecule.name]
                        + 1
                        + _safe_number(last_molecule)
                    )
                else:
                    uniqueMoleculeODict[molecule.name] = 0
                moleculeDict[molecule.name] = []
            mol_sites = []
            moleculeDict[molecule.name].append(mol_sites)
            sites_by_molecule[molecule] = mol_sites
            last_molecule = molecule
        mol_sites.append(site)

    for site in top.virtual_sites:
        mol_sites = sites_by_molecule.get(site.molecule)
        if mol_sites is not None:
            mol_sites.append(site)

    if has_rigid:
        running_index = 0
        for molecule_name in uniqueMoleculeODict:
            for sites_list in moleculeDict[molecule_name]:
                for site in sites_list:
                    indexMap[site] = running_index
                    running_index += 1
    else:
        for idx, site in enumerate(itertools.chain(top.sites, top.virtual_sites)):
            indexMap[site] = idx

    return moleculeDict, indexMap, uniqueMoleculeODict
