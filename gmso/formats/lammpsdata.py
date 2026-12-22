"""Read and write LAMMPS data files."""

import copy
import datetime
import logging
import os
import re
from collections import namedtuple
from itertools import chain, count
from pathlib import Path

import numpy as np
import unyt as u
from unyt.array import allclose_units

import gmso
from gmso.abc.abstract_site import Molecule
from gmso.core.angle import Angle
from gmso.core.atom import Atom
from gmso.core.atom_type import AtomType
from gmso.core.bond import Bond
from gmso.core.box import Box
from gmso.core.dihedral import Dihedral
from gmso.core.element import element_by_mass
from gmso.core.improper import Improper
from gmso.core.topology import Topology
from gmso.core.views import PotentialFilters
from gmso.exceptions import EngineIncompatibilityError
from gmso.formats.formats_registry import loads_as, saves_as
from gmso.lib.potential_templates import PotentialTemplateLibrary
from gmso.utils.compatibility import check_compatibility
from gmso.utils.conversions import convert_kelvin_to_energy_units
from gmso.utils.expression import NullPotentialExpression
from gmso.utils.nonbonded import (
    explicit_pair_types,
    lj_reference_potentials,
    mix_sigma_epsilon,
)
from gmso.utils.sorting import (
    reindex_molecules,
    sort_by_types,
    sort_connection_members,
)
from gmso.utils.topology_ops import copy_connections
from gmso.utils.units import LAMMPS_UnitSystems, write_out_parameter_and_units

logger = logging.getLogger(__name__)

pfilter = PotentialFilters.UNIQUE_SORTED_NAMES

# The LAMMPS pair style of each potential form, the order it expects the
# coefficients in, and whether it combines parameters for unlike pairs. Only
# lj/cut combines, so every other cross pair needs a PairPotentialType.
PairStyle = namedtuple("PairStyle", ("name", "parameters", "combines"))
PAIR_STYLES = {
    "LennardJonesPotential": PairStyle("lj/cut", ("epsilon", "sigma"), True),
    "BuckinghamPotential": PairStyle("buck", ("A", "rho", "C"), False),
}

# Pair styles whose Pair Coeffs rows begin with the 12-6 epsilon and sigma, the
# only ones the reader parses. lj/cut also covers lj/cut/coul/long and the like.
# A bare "lj", which some files carry though it is no lammps style, is read too.
LJ_PAIR_STYLES = ("lj/cut", "lj/charmm", "lj/long")

# One row of a pair coefficient section. i and j are zero based indices into the
# sorted atom types, so the written type ids are i + 1 and j + 1.
PairRow = namedtuple(
    "PairRow", ("i", "j", "style", "parameters", "expression", "iname", "jname")
)

# A resolved pair coefficient section. engine_mixes is True when only the self
# interactions are written and LAMMPS combines the unlike pairs itself.
PairSection = namedtuple(
    "PairSection",
    ("rows", "used_styles", "name", "pair_style", "hybrid", "engine_mixes"),
)


# TODO: Write in header of each potential type any conversions that happened
# TODO: write in file header the source of the xml
@saves_as(".lammps", ".lammpsdata", ".data")
def write_lammpsdata(
    top: "Topology",
    filename: str | Path,
    atom_style: str = "full",
    unit_style: str = "real",
    strict_potentials: bool = False,
    strict_units: bool = False,
    lj_cfactorsDict: dict | None = None,
) -> None:
    """Write a LAMMPS data file from a :class:`~gmso.Topology`.

    Parameters
    ----------
    top : gmso.Topology
        Typed topology to write.
    filename : str or pathlib.Path
        Path of the output file.
    atom_style : str, optional, default='full'
        LAMMPS atom style.  Supported values: ``'full'``, ``'atomic'``,
        ``'charge'``, ``'molecular'``, ``'full + dipole + sphere'``.
    unit_style : str, optional, default='real'
        LAMMPS unit system.  Supported values: ``'real'``, ``'lj'``,
        ``'metal'``, ``'si'``, ``'cgs'``, ``'electron'``, ``'micro'``,
        ``'nano'``.
    strict_potentials : bool, optional, default=False
        When ``True``, raise an error if any potential style is not directly
        supported instead of attempting an automatic conversion. Automatic
        conversions leave the input topology's bonded potentials unchanged.
    strict_units : bool, optional, default=False
        When ``True``, raise an error if parameter units do not match the
        target unit style instead of converting automatically.
    lj_cfactorsDict : dict, optional, default=None
        Used only when ``unit_style='lj'``.  A dict with any subset of keys
        ``'mass'``, ``'energy'``, ``'length'``, ``'charge'`` that override the
        default non-dimensionalisation factors (which are derived from the
        largest values found in the topology). The default ``'length'`` and
        ``'energy'`` are the largest sigma and epsilon of the atom types and
        PairPotentialTypes. For Buckingham potentials, supply both
        ``'length'`` and ``'energy'`` explicitly.

    Returns
    -------
    None
        Writes the LAMMPS data file to *filename* in place.

    Notes
    -----
    Applicable PairPotentialTypes are written as ``PairIJ Coeffs``, including
    all cross terms. Buckingham also requires ``PairIJ Coeffs`` because its
    parameters are not combined. A Lennard-Jones-only topology without
    explicit pairs uses ``Pair Coeffs`` and leaves mixing to LAMMPS. For
    Lorentz mixing, set ``pair_modify mix arithmetic`` in the input script.

    Lennard-Jones epsilon values in Kelvin are converted to energy before
    mixing and writing.

    See https://docs.lammps.org/read_data.html for a full description of the
    LAMMPS data format.  Only a subset of atom styles, potential styles, and
    unit styles are currently supported.

    Examples
    --------
    Input setup for a charged LJ/Buckingham system written in real units::

        units real
        atom_style full
        pair_style hybrid/overlay buck 12.0 lj/cut 12.0 coul/long 12.0
        read_data system.data
        pair_coeff * * coul/long
        kspace_style pppm 1.0e-8

    """
    if atom_style not in [
        "full",
        "atomic",
        "molecular",
        "charge",
        "full + dipole + sphere",
    ]:
        raise ValueError(
            f'Atom style "{atom_style}" is invalid or is not currently supported'
        )

    if unit_style not in [
        "real",
        "lj",
        "metal",
        "si",
        "cgs",
        "electron",
        "micro",
        "nano",
    ]:
        raise ValueError(
            f'Unit style "{unit_style}" is invalid or is not currently supported'
        )
    if unit_style != "lj" and lj_cfactorsDict:
        raise ValueError("lj_cfactorsDict argument is only used if unit_style is lj.")
    base_unyts = LAMMPS_UnitSystems(unit_style)
    default_parameterMaps = {  # TODO: sites are not checked currently because gmso
        # doesn't store pair potential eqn the same way as the connections.
        "impropers": [
            "HarmonicImproperPotential",
            "HarmonicTorsionPotential",
            "PeriodicTorsionPotential",
        ],
        "dihedrals": ["OPLSTorsionPotential", "PeriodicTorsionPotential"],
        "angles": ["LAMMPSHarmonicAnglePotential"],
        "bonds": ["LAMMPSHarmonicBondPotential"],
        # "sites":"LennardJonesPotential",
        # "sites":"CoulombicPotential"
    }

    # TODO: Use strict_x, (e.g. x=bonds) to validate what topology attrs to convert
    if not strict_potentials and any(
        getattr(top, container) for container in default_parameterMaps
    ):
        top = copy_connections(top, default_parameterMaps)
        _try_default_potential_conversions(top, default_parameterMaps)
    potentialsMap = _validate_potential_compatibility(top)
    potential_typesDict = {}
    for potential in potentialsMap:
        pot_container = potential.__class__.__name__
        potStr = pot_container.lower() + "s"
        potStr = potStr[:-5] + "_" + potStr[-5:]
        if not potential_typesDict.get(potStr):
            potential_typesDict[potStr] = {potentialsMap[potential]}
        else:
            potential_typesDict[potStr].add(potentialsMap[potential])

    dihedral_parser = _identify_dihedral_parser(top, potential_typesDict)
    improper_parser = _identify_improper_parser(top, potential_typesDict)

    if strict_units:
        _validate_unit_compatibility(top, base_unyts)
    else:
        if base_unyts and unit_style != "lj":
            lj_cfactorsDict = None
        else:  # LJ unit styles
            if lj_cfactorsDict is None:
                lj_cfactorsDict = {}
            source_factorsList = list(lj_cfactorsDict.keys())
            defaultsList = ["length", "energy", "mass", "charge"]
            for source_factor in defaultsList + source_factorsList:
                if source_factor not in defaultsList:
                    raise ValueError(
                        f"Conversion factor {source_factor} is not used. Pleas only provide some of {defaultsList}"
                    )
                if lj_cfactorsDict.get(source_factor):
                    continue
                default_val_from_topology = _default_lj_val(top, source_factor)
                lj_cfactorsDict[source_factor] = lj_cfactorsDict.get(
                    source_factor, default_val_from_topology
                )
            # Reduced temperatures and timesteps depend on these, so report them
            logger.info(
                f"Writing in lj units with the reference values {lj_cfactorsDict}."
            )

    reindex_molecules(top)  # reset the topology molecule index to match with lammps
    # Resolved before the file is opened so an uncovered type pair raises
    # without leaving a partly written file behind.
    write_gcpm = _has_gcpm_pairtypes(top)
    pair_section = (
        _resolve_pairtypes(top, potentialsMap)
        if top.is_fully_typed() and not write_gcpm
        else None
    )
    path = Path(filename)
    if not path.parent.exists():
        msg = "Provided path to file that does not exist"
        raise FileNotFoundError(msg)

    with open(path, "w") as out_file:
        _write_header(out_file, top, atom_style, dihedral_parser)
        _write_box(out_file, top, base_unyts, lj_cfactorsDict)
        all_ordered_typesDict = {}
        if top.is_fully_typed():
            _write_atomtypes(out_file, top, base_unyts, lj_cfactorsDict)
            if write_gcpm:
                _write_gcpm_pairstyle(out_file, top, base_unyts, lj_cfactorsDict)
            else:
                _write_pairtypes(out_file, pair_section, base_unyts, lj_cfactorsDict)
            if top.bond_types:
                sorted_bondsList = _write_bondtypes(
                    out_file, top, base_unyts, lj_cfactorsDict
                )
                all_ordered_typesDict["bonds"] = sorted_bondsList
            if top.angle_types:
                sorted_anglesList = _write_angletypes(
                    out_file, top, base_unyts, lj_cfactorsDict
                )
                all_ordered_typesDict["angles"] = sorted_anglesList
            if top.dihedral_types:
                sorted_dihedralsList = (
                    _write_dihedraltypes(  # return a list of dihedraltypes
                        out_file,
                        top,
                        base_unyts,
                        dihedral_parser,
                        lj_cfactorsDict,
                    )
                )
                all_ordered_typesDict["dihedrals"] = sorted_dihedralsList
            if top.improper_types:
                sorted_impropersList = _write_impropertypes(
                    out_file, top, base_unyts, improper_parser, lj_cfactorsDict
                )
                all_ordered_typesDict["impropers"] = sorted_impropersList

        _write_site_data(out_file, top, atom_style, base_unyts, lj_cfactorsDict)
        for conn in ["bonds", "angles", "dihedrals", "impropers"]:
            connIter = getattr(top, conn)
            conn_typesList = all_ordered_typesDict.get(conn)
            if connIter and conn_typesList:
                _write_conn_data(out_file, top, conn, conn_typesList)


@loads_as(".lammps", ".lammpsdata", ".data")
def read_lammpsdata(
    filename: str | Path,
    atom_style: str = "full",
    unit_style: str = "real",
) -> "Topology":
    """Read a LAMMPS data file and return a :class:`~gmso.Topology`.

    Parameters
    ----------
    filename : str or pathlib.Path
        Path to the LAMMPS data file.
    atom_style : str, optional, default='full'
        LAMMPS atom style used in the data file.  Currently only ``'full'``
        is supported; supply the correct value or parsing will fail.
    unit_style : str, optional, default='real'
        LAMMPS unit style used when the data file was written.  Supported
        values: ``'real'``, ``'lj'``, ``'metal'``, ``'si'``, ``'cgs'``,
        ``'electron'``, ``'micro'``, ``'nano'``.

    Returns
    -------
    gmso.Topology
        Typed topology parsed from *filename*.

    Notes
    -----
    This reader is a work in progress.  Currently supported styles:

    * Atom styles: ``'full'``
    * Pair potential styles: 12-6 Lennard-Jones
    * Bond styles: ``'harmonic'``, ``'fene'``
    * Angle styles: ``'harmonic'``
    * Dihedral styles: ``'opls'``
    * Improper styles: ``'harmonic'``

    ``PairIJ Coeffs`` and non-Lennard-Jones ``Pair Coeffs`` are not read.
    A warning is logged and atom types keep their default parameters.

    """
    top = Topology()

    # Validate 'atom_style'
    if atom_style not in ["full"]:
        raise ValueError(
            f'Atom Style "{atom_style}" is invalid or is not currently supported'
        )

    # Validate 'unit_style'
    if unit_style not in [
        "real",
        "lj",
        "metal",
        "si",
        "cgs",
        "electron",
        "micro",
        "nano",
    ]:
        raise ValueError(
            f'Unit Style "{unit_style}" is invalid or is not currently supported'
        )
    base_unyts = LAMMPS_UnitSystems(unit_style)

    # Parse box information
    _get_box_coordinates(filename, base_unyts, top)
    # Parse atom type information
    top, type_list = _get_ff_information(filename, base_unyts, top)
    # Parse atom information
    _get_atoms(filename, top, base_unyts, type_list)
    # Parse connection (bonds, angles, dihedrals, impropers) information
    # TODO: Add more atom styles
    if atom_style in ["full"]:
        _get_connection(filename, top, base_unyts, connection_type="bond")
        _get_connection(filename, top, base_unyts, connection_type="angle")
        _get_connection(filename, top, base_unyts, connection_type="dihedral")
        _get_connection(filename, top, base_unyts, connection_type="improper")

    top.update_topology()

    return top


def get_units(base_unyts, dimension):
    """Get u.Unit for specific LAMMPS unit style with given dimension."""
    # Need separate angle units for harmonic force constant and angle
    if base_unyts.usystem.name == "lj":
        if dimension == "angle":
            return u.radian
        return u.dimensionless

    if dimension == "angle_eq":
        return u.degree  # LAMMPS specifies different units for some angles, such as equilibrium angles

    return u.Unit(base_unyts.usystem[dimension], registry=base_unyts.reg)


def _get_connection(filename, topology, base_unyts, connection_type):
    """Parse connection types."""
    # TODO: check for other connection types besides the defaults
    with open(filename, "r") as lammps_file:
        types = False
        for i, line in enumerate(lammps_file):
            if connection_type in line.split():
                n_connection_types = int(line.split()[0])
                types = True
            if connection_type.capitalize() in line.split():
                break
    if types is False:
        return topology
    templates = PotentialTemplateLibrary()
    with open(filename, "r") as f:
        connection_type_lines = f.readlines()[i + 2 : i + n_connection_types + 2]
    connection_type_list = []
    for line in connection_type_lines:
        if connection_type == "bond":
            template_potential = templates["LAMMPSHarmonicBondPotential"]
            # Multiply 'k' by 2 since LAMMPS includes 1/2 in the term
            conn_params = {
                "k": float(line.split()[1])
                * get_units(base_unyts, "energy")
                / get_units(base_unyts, "length") ** 2
                * 2,
                "r_eq": float(line.split()[2]) * get_units(base_unyts, "length"),
            }
            name = template_potential.name
            expression = template_potential.expression
            variables = template_potential.independent_variables
            c_type = gmso.BondType(
                name=name,
                parameters=conn_params,
                expression=expression,
                independent_variables=variables,
            )
        elif connection_type == "angle":
            template_potential = templates["LAMMPSHarmonicAnglePotential"]
            # Multiply 'k' by 2 since LAMMPS includes 1/2 in the term
            conn_params = {
                "k": float(line.split()[1])
                * get_units(base_unyts, "energy")
                / get_units(base_unyts, "angle") ** 2
                * 2,
                "theta_eq": float(line.split()[2]) * get_units(base_unyts, "angle_eq"),
            }
            name = template_potential.name
            expression = template_potential.expression
            variables = template_potential.independent_variables
            c_type = gmso.AngleType(
                name=name,
                parameters=conn_params,
                expression=expression,
                independent_variables=variables,
            )
        elif connection_type == "dihedral":
            template_potential = templates["OPLSTorsionPotential"]
            conn_params = {
                "k1": float(line.split()[1]) * get_units(base_unyts, "energy"),
                "k2": float(line.split()[2]) * get_units(base_unyts, "energy"),
                "k3": float(line.split()[3]) * get_units(base_unyts, "energy"),
                "k4": float(line.split()[4]) * get_units(base_unyts, "energy"),
            }
            name = template_potential.name
            expression = template_potential.expression
            variables = template_potential.independent_variables
            c_type = gmso.DihedralType(
                name=name,
                parameters=conn_params,
                expression=expression,
                independent_variables=variables,
            )
        elif connection_type == "improper":
            template_potential = templates["HarmonicImproperPotential"]
            conn_params = {
                "k": float(line.split()[2])
                * get_units(base_unyts, "energy")
                / get_units(base_unyts, "energy") ** 2
                * 2,
                "phi_eq": float(line.split()[3]) * get_units(base_unyts, "angle_eq"),
            }
            name = template_potential.name
            expression = template_potential.expression
            variables = template_potential.independent_variables
            c_type = gmso.ImproperType(
                name=name,
                parameters=conn_params,
                expression=expression,
                independent_variables=variables,
            )

        connection_type_list.append(c_type)

    with open(filename, "r") as lammps_file:
        for i, line in enumerate(lammps_file):
            if connection_type + "s" in line.split():
                n_connections = int(line.split()[0])
            if connection_type.capitalize() + "s" in line.split():
                break
    with open(filename, "r") as f:
        connection_lines = f.readlines()[i + 2 : i + n_connections + 2]
    # Determine number of sites to generate
    if connection_type == "bond":
        n_sites = 2
    elif connection_type == "angle":
        n_sites = 3
    else:
        n_sites = 4
    for i, line in enumerate(connection_lines):
        site_list = []
        for j in range(n_sites):
            site = topology.sites[int(line.split()[j + 2]) - 1]
            site_list.append(site)
        ctype = copy.copy(connection_type_list[int(line.split()[1]) - 1])
        ctype.member_types = tuple(x.atom_type.name for x in site_list)
        ctype.member_classes = ctype.member_types
        if connection_type == "bond":
            connection = Bond(
                connection_members=site_list,
                bond_type=ctype,
            )
        elif connection_type == "angle":
            connection = Angle(
                connection_members=site_list,
                angle_type=ctype,
            )
        elif connection_type == "dihedral":
            connection = Dihedral(
                connection_members=site_list,
                dihedral_type=ctype,
            )
        elif connection_type == "improper":
            connection = Improper(
                connection_members=site_list,
                improper_type=ctype,
            )
        topology.add_connection(connection)

    return topology


def _get_atoms(filename, topology, base_unyts, type_list):
    """Parse the atom information in the LAMMPS data file."""
    with open(filename, "r") as lammps_file:
        for i, line in enumerate(lammps_file):
            if "atoms" in line.split():
                n_atoms = int(line.split()[0])
            if "Atoms" in line.split():
                break
    with open(filename, "r") as f:
        atom_lines = f.readlines()[i + 2 : i + n_atoms + 2]
    for line in atom_lines:
        atom_line = line.split()
        atom_type = atom_line[2]
        charge = u.unyt_quantity(float(atom_line[3]), get_units(base_unyts, "charge"))
        coord = u.unyt_array(
            [float(atom_line[4]), float(atom_line[5]), float(atom_line[6])]
        ) * get_units(base_unyts, "length")
        site = Atom(
            charge=charge,
            position=coord,
            atom_type=copy.deepcopy(type_list[int(atom_type) - 1]),  # 0-index
            molecule=Molecule(
                name=atom_line[1], number=int(atom_line[1]) - 1
            ),  # 0-index
        )
        element = element_by_mass(site.atom_type.mass.value)
        site.name = element.name if element else site.atom_type.name
        site.element = element
        topology.add_site(site)

    return topology


def _get_box_coordinates(filename, base_unyts, topology):
    """Parse box information."""
    with open(filename, "r") as lammps_file:
        for line in lammps_file:
            if "xlo" in line.split():
                break
        x_line = line.split()
        y_line = lammps_file.readline().split()
        z_line = lammps_file.readline().split()

        x = float(x_line[1]) - float(x_line[0])
        y = float(y_line[1]) - float(y_line[0])
        z = float(z_line[1]) - float(z_line[0])

        # Check if box is triclinic
        tilts = lammps_file.readline().split()
        if "xy" in tilts:
            xy = float(tilts[0])
            xz = float(tilts[1])
            yz = float(tilts[2])

            xhi = float(x_line[1]) - np.max([0.0, xy, xz, xy + xz])
            xlo = float(x_line[0]) - np.min([0.0, xy, xz, xy + xz])
            yhi = float(y_line[1]) - np.max([0.0, yz])
            ylo = float(y_line[0]) - np.min([0.0, yz])
            zhi = float(z_line[1])
            zlo = float(z_line[0])

            lx = xhi - xlo
            ly = yhi - ylo
            lz = zhi - zlo

            c = np.sqrt(lz**2 + xz**2 + yz**2)
            b = np.sqrt(ly**2 + xy**2)
            a = lx

            alpha = np.arccos((yz * ly + xy * xz) / (b * c))
            beta = np.arccos(xz / c)
            gamma = np.arccos(xy / b)

            # Box Information
            lengths = u.unyt_array([a, b, c], get_units(base_unyts, "length"))
            angles = u.unyt_array([alpha, beta, gamma], get_units(base_unyts, "angle"))
            topology.box = Box(lengths, angles)
        else:
            # Box Information
            lengths = u.unyt_array([x, y, z], get_units(base_unyts, "length"))
            topology.box = Box(lengths)

        return topology


def _get_ff_information(filename, base_unyts, topology):
    """Parse atom-type information."""
    with open(filename, "r") as lammps_file:
        types = False
        for i, line in enumerate(lammps_file):
            if "atom" in line:
                n_atomtypes = int(line.split()[0])
                types = True
            elif "Masses" in line:
                break
    if types is False:
        return topology
    with open(filename, "r") as f:
        mass_lines = f.readlines()[i + 2 : i + n_atomtypes + 2]
    type_list = []
    for line in mass_lines:
        atom_type = AtomType(
            name=line.split()[0],
            mass=float(line.split()[1]) * get_units(base_unyts, "mass"),
        )
        type_list.append(atom_type)

    pair_start = None
    pair_style = None
    with open(filename, "r") as lammps_file:
        for i, line in enumerate(lammps_file):
            # The comment on a section line names the pair style
            section, _, comment = line.partition("#")
            section = section.strip()
            if section == "Pair Coeffs":
                pair_start = i
                pair_style = _pair_style_name(comment)
                break
            elif section == "PairIJ Coeffs":
                logger.warning(
                    "Reading PairIJ Coeffs is not supported, so the atom types "
                    f"in {filename} keep their default parameters."
                )
                break
    if pair_start is None:
        return topology, type_list
    if pair_style not in (None, "lj") and not pair_style.startswith(LJ_PAIR_STYLES):
        logger.warning(
            f"Reading Pair Coeffs is only supported for Lennard-Jones pair styles, "
            f"not {pair_style}, so the atom types in {filename} keep their default "
            "parameters."
        )
        return topology, type_list

    # Need to figure out if we're going have mixing rules printed out
    # Currently only reading in LJ params
    warn_ljcutBool = False
    with open(filename, "r") as f:
        pair_lines = f.readlines()[pair_start + 2 : pair_start + n_atomtypes + 2]
    for i, pair in enumerate(pair_lines):
        # A row carries the atom type name in a trailing comment when GMSO wrote it.
        columns = pair.split("#")[0].split()
        if len(columns) < 3:
            continue
        if len(columns) > 3:
            warn_ljcutBool = True
        type_list[i].parameters["epsilon"] = float(columns[1]) * get_units(
            base_unyts, "energy"
        )
        type_list[i].parameters["sigma"] = float(columns[2]) * get_units(
            base_unyts, "length"
        )

    if warn_ljcutBool:
        logger.info(
            "Currently not reading in LJ cutoff values."
            "These should be specified in the engine run files."
        )

    return topology, type_list


def _pair_style_name(comment):
    """Return the pair style named by a section line's comment, or None.

    GMSO versions before PairIJ Coeffs support wrote the expression there
    instead, which is not a pair style name.
    """
    words = comment.split()
    if words and re.fullmatch(r"[a-z][\w/.-]*", words[0]):
        return words[0]
    return None


def _accepted_potentials():
    """List of accepted potentials that LAMMPS can support."""
    templates = PotentialTemplateLibrary()
    lennard_jones_potential = templates["LennardJonesPotential"]
    gcpm_pair_potential = templates["GCPMPairPotential"]
    buckingham_potential = templates["BuckinghamPotential"]
    harmonic_bond_potential = templates["LAMMPSHarmonicBondPotential"]
    fene_bond_potential = templates["LAMMPSFENEBondPotential"]
    harmonic_angle_potential = templates["LAMMPSHarmonicAnglePotential"]
    harmonic_dihedral_potential = templates["LAMMPSHarmonicDihedralPotential"]
    periodic_torsion_potential = templates["PeriodicTorsionPotential"]
    harmonic_improper_potential = templates["HarmonicImproperPotential"]
    opls_torsion_potential = templates["OPLSTorsionPotential"]
    accepted_potentialsList = [
        lennard_jones_potential,
        buckingham_potential,
        NullPotentialExpression(),
        harmonic_bond_potential,
        fene_bond_potential,
        harmonic_angle_potential,
        harmonic_dihedral_potential,
        periodic_torsion_potential,
        harmonic_improper_potential,
        opls_torsion_potential,
        gcpm_pair_potential,
    ]
    return accepted_potentialsList


def _validate_potential_compatibility(top):
    """Check compatability of topology object potentials with LAMMPSDATA format."""
    pfilter = PotentialFilters.UNIQUE_EXPRESSION
    pot_types = check_compatibility(
        top, _accepted_potentials(), site_pfilter=pfilter, conn_pfilter=pfilter
    )
    return pot_types


def _validate_unit_compatibility(top, base_unyts):
    """Check compatability of topology object units with LAMMPSDATA format."""
    for attribute in ["sites", "bonds", "angles", "dihedrals", "impropers"]:
        if attribute == "sites":
            atype = "atom_types"
        else:
            atype = attribute[:-1] + "_types"
        parametersList = [
            (parameter, name)
            for attr_type in getattr(top, atype)
            for name, parameter in attr_type.parameters.items()
        ]
        for parameter, name in parametersList:
            assert np.isclose(
                float(base_unyts.convert_parameter(parameter, n_decimals=6, name=name)),
                parameter.value,
                atol=1e-3,
            ), (
                f"Units System {base_unyts.usystem} is not compatible with {atype} with value {parameter}"
            )


def _write_header(out_file, top, atom_style, dihedral_parser):
    """Write Lammps file header."""
    out_file.write(
        "{} written by {} at {} using the GMSO LAMMPS Writer\n\n\n".format(
            top.name if top.name is not None else "Topology",
            os.environ.get("USER"),
            str(datetime.datetime.now(datetime.timezone.utc).astimezone()),
        )
    )
    out_file.write(f"{top.n_sites + top.n_virtual_sites:d} atoms\n")
    if atom_style in ["full", "molecular"]:
        out_file.write(f"{top.n_bonds:d} bonds\n")
        out_file.write(f"{top.n_angles:d} angles\n")
        if dihedral_parser in [parse_opls_style_dihedral]:  # no layered dihedrals
            n_dihedrals = top.n_dihedrals
        elif dihedral_parser in [parse_charmm_style_dihedral]:  # layered dihedrals
            n_dihedrals = 0
            for dihedral in top.dihedrals:
                param = next(iter(dihedral.dihedral_type.parameters.values()))
                if isinstance(param, u.unyt_quantity):
                    n_dihedrals += 1
                else:
                    n_dihedrals += len(param)
        elif dihedral_parser is None:
            n_dihedrals = 0
        out_file.write(f"{n_dihedrals:d} dihedrals\n")
        out_file.write(f"{top.n_impropers:d} impropers\n\n")

    # TODO: allow users to specify filter_by syntax
    n_atomtypes = len(top.atom_types(filter_by=pfilter))
    n_atomtypes += len(
        set(
            {
                site.virtual_type.name: site.virtual_type for site in top.virtual_sites
            }.values()
        )
    )
    out_file.write(f"{n_atomtypes:d} atom types\n")
    if top.n_bonds > 0 and atom_style in ["full", "molecular"]:
        out_file.write(f"{len(top.bond_types(filter_by=pfilter)):d} bond types\n")
    if top.n_angles > 0 and atom_style in ["full", "molecular"]:
        out_file.write(f"{len(top.angle_types(filter_by=pfilter)):d} angle types\n")
    if top.n_dihedrals > 0 and atom_style in ["full", "molecular"]:
        unique_dtypes = top.dihedral_types(filter_by=pfilter)
        nkeys = len(next(iter(unique_dtypes)).parameters.keys())
        nparams = 0  # write out the total number of found for dihedrals
        for potential in unique_dtypes:
            for param in potential.parameters.values():
                paramList = param.tolist()
                if isinstance(paramList, float):
                    nparams += 1
                else:
                    for _ in param.tolist():
                        nparams += 1
        ntypes = int(
            nparams / nkeys
        )  # allows us to count multiples for ones stored in a single object
        out_file.write(f"{ntypes:d} dihedral types\n")
    if top.n_impropers > 0 and atom_style in ["full", "molecular"]:
        out_file.write(
            f"{len(top.improper_types(filter_by=pfilter)):d} improper types\n"
        )

    out_file.write("\n")


def _write_box(out_file, top, base_unyts, cfactorsDict):
    """Write GMSO Topology box to LAMMPS file."""
    if allclose_units(
        top.box.angles,
        u.unyt_array([90, 90, 90], "degree"),
        rtol=1e-5,
        atol=1e-8,
    ):
        box_lengths = [
            float(base_unyts.convert_parameter(top.box.lengths[i], cfactorsDict))
            for i in range(3)
        ]
        for i, dim in enumerate(["x", "y", "z"]):
            out_file.write(f"{0:.6f} {box_lengths[i]:.6f} {dim}lo {dim}hi\n")
        out_file.write("0.000000 0.000000 0.000000 xy xz yz\n")
    else:
        box_lengths = [
            float(base_unyts.convert_parameter(top.box.lengths[i], cfactorsDict))
            for i in range(3)
        ]
        vectors = (box_lengths * top.box.get_unit_vectors().T).T

        xhi = vectors[0][0]
        yhi = vectors[1][1]
        zhi = vectors[2][2]
        xy = vectors[1][0]
        xz = vectors[2][0]
        yz = vectors[2][1]
        xlo = u.unyt_array(0, xy.units)
        ylo = u.unyt_array(0, xy.units)
        zlo = u.unyt_array(0, xy.units)

        xlo_bound = xlo + u.unyt_array(np.min([0.0, xy, xz, xy + xz]), xy.units)
        xhi_bound = xhi + u.unyt_array(np.max([0.0, xy, xz, xy + xz]), xy.units)
        ylo_bound = ylo + u.unyt_array(np.min([0.0, yz]), xy.units)
        yhi_bound = yhi + u.unyt_array(np.max([0.0, yz]), xy.units)
        zlo_bound = zlo
        zhi_bound = zhi

        out_file.write(f"{xlo_bound.value:.6f} {xhi_bound.value:.6f} xlo xhi\n")
        out_file.write(f"{ylo_bound.value:.6f} {yhi_bound.value:.6f} ylo yhi\n")
        out_file.write(f"{zlo_bound.value:.6f} {zhi_bound.value:.6f} zlo zhi\n")
        out_file.write(f"{xy.value:.6f} {xz.value:.6f} {yz.value:.6f} xy xz yz\n")


def _write_atomtypes(out_file, top, base_unyts, cfactorsDict):
    """Write out atomtypes in GMSO topology to LAMMPS file."""
    out_file.write("\nMasses\n")
    out_file.write(f"#\tmass ({base_unyts.usystem['mass']})\n")
    atypesView = sorted(top.atom_types(filter_by=pfilter), key=lambda x: x.name)
    atypesView += sorted(
        {vsite.virtual_type for vsite in top.virtual_sites}, key=lambda x: x.name
    )
    for atom_type in atypesView:
        if isinstance(atom_type, gmso.VirtualType):
            mass = 1e-100
        else:
            mass = float(base_unyts.convert_parameter(atom_type.mass, cfactorsDict))
        out_file.write(
            f"{atypesView.index(atom_type) + 1:d}\t{mass:.6g}\t# {atom_type.name}\n"
        )


def _has_gcpm_pairtypes(top):
    """Return True when the topology's pair potential types are GCPM."""
    return bool(top.pairpotential_types) and (
        top.pairpotential_types[0].name == "GCPMPairPotential"
    )


def _write_gcpm_pairstyle(out_file, top, base_unyts, cfactorsDict):
    """Write GCPM pair potential types to LAMMPS file."""
    first_pairtype = top.pairpotential_types[0]
    out_file.write(f"\nPair Coeffs # {first_pairtype.expression}\n")
    pair_style_orderTuple = ("epsilon", "sigma", "gamma_exp6", "alpha", "sigmai")
    param_labels = [
        write_out_parameter_and_units(
            key,
            convert_kelvin_to_energy_units(first_pairtype.parameters[key], "kJ"),
            base_unyts,
        )
        for key in pair_style_orderTuple
    ]

    out_file.write("#\t" + "\t".join(param_labels) + "\n")
    pair_types = list(top.pairpotential_types)
    pair_types.sort(key=lambda x: sorted(x.member_types))
    for idx, pair_type in enumerate(pair_types):
        member_types = sorted([mem for mem in pair_type.member_types])
        out_file.write(
            "{}\t{:7}\t{:7}\t\t# {}\t{}\n".format(
                idx + 1,
                *member_types,
                *[
                    base_unyts.convert_parameter(
                        convert_kelvin_to_energy_units(pair_type.parameters[key], "kJ"),
                        cfactorsDict,
                        n_decimals=6,
                    )
                    for key in pair_style_orderTuple
                ],
            )
        )


def _atom_type_styles(top, potentialsMap):
    """Map each atom type name to its pair style, None when it has no parameters."""
    by_expression = {
        str(atom_type.expression): PAIR_STYLES[potentialsMap[atom_type]]
        for atom_type in top.atom_types(filter_by=PotentialFilters.UNIQUE_EXPRESSION)
        if not isinstance(atom_type.potential_expression, NullPotentialExpression)
    }
    return {
        atom_type.name: (
            None
            if isinstance(atom_type.potential_expression, NullPotentialExpression)
            else by_expression[str(atom_type.expression)]
        )
        for atom_type in top.atom_types(filter_by=pfilter)
    }


def _pair_row(itype, jtype, styles, explicit_pairs, combining_rule):
    """Return the pair style, parameters and expression of one type pair.

    Returns
    -------
    tuple
        The PairStyle, the parameters to write, and the expression they came
        from. All three are None when nothing parameterizes the pair.
    """
    explicit = explicit_pairs.get((itype.name, jtype.name))
    if explicit:
        return explicit
    style = styles[itype.name]
    if style is None:
        return None, None, None
    if itype.name == jtype.name:
        return style, itype.parameters, itype.expression
    if style != styles[jtype.name] or not style.combines:
        return None, None, None
    sigma, epsilon = mix_sigma_epsilon((itype, jtype), combining_rule)
    return style, {"sigma": sigma, "epsilon": epsilon}, itype.expression


def _pair_coefficients(parameters, param_keys, base_unyts, cfactorsDict):
    """Return each pair coefficient as a string in the output unit style."""
    return [
        base_unyts.convert_parameter(
            convert_kelvin_to_energy_units(parameters[key], "kJ"),
            cfactorsDict,
            n_decimals=5,
        )
        for key in param_keys
    ]


def _resolve_pairtypes(top, potentialsMap):
    """Return the contents of a topology's pair coefficient section.

    Resolves a Pair Coeffs section holding only the self interactions (A-A)
    when one pair style covers the topology, that style combines parameters,
    and no PairPotentialType applies, which leaves the unlike pairs (A-B) to
    LAMMPS. Otherwise PairIJ Coeffs, which LAMMPS requires to hold every i <= j
    pair and which turns its mixing off, so the unlike pairs are combined here.
    With more than one pair style every row names its own, for pair_style
    hybrid.

    Returns
    -------
    PairSection

    Raises
    ------
    EngineIncompatibilityError
        If no atom type parameters or PairPotentialType cover a type pair.
    """
    sorted_atomtypes = sorted(top.atom_types(filter_by=pfilter), key=lambda x: x.name)
    explicit_pairs = {
        members: (
            PAIR_STYLES[potentialsMap[pairpotential_type]],
            pairpotential_type.parameters,
            pairpotential_type.expression,
        )
        for members, pairpotential_type in explicit_pair_types(
            top, {atom_type.name for atom_type in sorted_atomtypes}
        ).items()
    }
    styles = _atom_type_styles(top, potentialsMap)

    rows, uncovered = [], []
    for i, itype in enumerate(sorted_atomtypes):
        for j, jtype in enumerate(sorted_atomtypes[i:], start=i):
            style, parameters, expression = _pair_row(
                itype, jtype, styles, explicit_pairs, top.combining_rule
            )
            if style is None:
                uncovered.append((itype.name, jtype.name))
            else:
                rows.append(
                    PairRow(i, j, style, parameters, expression, itype.name, jtype.name)
                )
    if uncovered:
        raise EngineIncompatibilityError(
            f"Nothing parameterizes the type pairs {uncovered} of the topology "
            f"{top}. Parameters are combined only within a pair style that "
            "supports it, so add a PairPotentialType for each of those pairs."
        )

    used_styles = sorted({row.style for row in rows})
    hybrid = len(used_styles) > 1
    # When true, only self interactions (A-A) are written and LAMMPS mixes the
    # unlike pairs (A-B) itself.
    engine_mixes = not explicit_pairs and not hybrid and used_styles[0].combines
    if hybrid:
        name = "PairIJ Coeffs"
        pair_style = "hybrid " + " ".join(style.name for style in used_styles)
    else:
        name = "Pair Coeffs" if engine_mixes else "PairIJ Coeffs"
        pair_style = used_styles[0].name
    return PairSection(rows, used_styles, name, pair_style, hybrid, engine_mixes)


def _write_pairtypes(out_file, pair_section, base_unyts, cfactorsDict):
    """Write a resolved pair coefficient section to LAMMPS file."""
    rows = pair_section.rows
    hybrid = pair_section.hybrid
    engine_mixes = pair_section.engine_mixes
    section = pair_section.name

    # read_data takes the comment on the section line as the pair style name and
    # warns when it does not match the one the input script defines.
    if hybrid:
        out_file.write(f"\n{section} # hybrid\n")
        out_file.write("#\ti\tj\tstyle\tcoefficients\n")
    else:
        out_file.write(f"\n{section} # {pair_section.pair_style}\n")
        param_labels = [
            write_out_parameter_and_units(
                key,
                convert_kelvin_to_energy_units(rows[0].parameters[key], "kJ"),
                base_unyts,
            )
            for key in pair_section.used_styles[0].parameters
        ]
        out_file.write("#\t" + "\t".join(param_labels) + "\n")

    forms = ", ".join(
        f"{style.name} for {expression}"
        for style, expression in {row.style: row.expression for row in rows}.items()
    )
    logger.info(
        f"Wrote {len(rows)} rows to {section} using {forms}. The input script "
        f"must define pair_style {pair_section.pair_style} with its cutoffs "
        "before read_data."
    )

    for row in rows:
        coefficients = "\t\t".join(
            f"{coefficient:7}"
            for coefficient in _pair_coefficients(
                row.parameters, row.style.parameters, base_unyts, cfactorsDict
            )
        )
        if engine_mixes:
            if row.i == row.j:
                out_file.write(f"{row.i + 1}\t{coefficients}\t\t# {row.iname}\n")
            continue
        style_name = f"{row.style.name}\t" if hybrid else ""
        out_file.write(
            f"{row.i + 1}\t{row.j + 1}\t{style_name}{coefficients}"
            f"\t\t# {row.iname}\t{row.jname}\n"
        )


def _write_bondtypes(out_file, top, base_unyts, cfactorsDict):
    """Write out bonds to LAMMPS file, using either Harmonic or FENE bonds."""
    first_bondtype = top.bonds[0].bond_type
    out_file.write(f"\nBond Coeffs #{first_bondtype.name}\n")
    worker_functions = {
        "LAMMPSHarmonicBondPotential": _write_harmonic_bonds,
        "LAMMPSFENEBondPotential": _write_fene_bonds,
    }
    return worker_functions[first_bondtype.name](
        out_file, top, first_bondtype, base_unyts, cfactorsDict
    )


def _write_harmonic_bonds(out_file, top, first_bondtype, base_unyts, cfactorsDict):
    bond_style_orderTuple = ("k", "r_eq")
    param_labels = [
        write_out_parameter_and_units(
            key,
            convert_kelvin_to_energy_units(first_bondtype.parameters[key], "kJ"),
            base_unyts,
        )
        for key in bond_style_orderTuple
    ]

    out_file.write("#\t" + "\t".join(param_labels) + "\n")
    bond_types = list(top.bond_types(filter_by=pfilter))
    bond_types.sort(key=lambda x: sorted(x.member_types))
    for idx, bond_type in enumerate(bond_types):
        member_types = sorted([bond_type.member_types[0], bond_type.member_types[1]])
        out_file.write(
            "{}\t{:7}\t{:7}\t\t# {}\t{}\n".format(
                idx + 1,
                *[
                    base_unyts.convert_parameter(
                        convert_kelvin_to_energy_units(bond_type.parameters[key], "kJ"),
                        cfactorsDict,
                        n_decimals=6,
                    )
                    for key in bond_style_orderTuple
                ],
                *member_types,
            )
        )
    return bond_types


def _write_fene_bonds(out_file, top, first_bondtype, base_unyts, cfactorsDict):
    """Setup `bond_style fene` Bond Type with 0 for sigma and epsilon parameters."""
    bond_style_orderTuple = ("K", "R0", "epsilon", "sigma")
    param_labels = [
        write_out_parameter_and_units(
            key,
            convert_kelvin_to_energy_units(first_bondtype.parameters[key], "kJ"),
            base_unyts,
        )
        for key in bond_style_orderTuple
    ]

    out_file.write("#\t" + "\t".join(param_labels) + "\n")
    bond_types = list(top.bond_types(filter_by=pfilter))
    bond_types.sort(key=lambda x: sorted(x.member_types))
    for idx, bond_type in enumerate(bond_types):
        member_types = sorted([bond_type.member_types[0], bond_type.member_types[1]])
        out_file.write(
            "{}\t{:7}\t{:7}\t{:7}\t{:7}\t# {}\t{}\n".format(
                idx + 1,
                *[
                    base_unyts.convert_parameter(
                        convert_kelvin_to_energy_units(bond_type.parameters[key], "kJ"),
                        cfactorsDict,
                        n_decimals=6,
                    )
                    for key in bond_style_orderTuple
                ],
                *member_types,
            )
        )
    return bond_types


def _write_angletypes(out_file, top, base_unyts, cfactorsDict):
    """Write out angles to LAMMPS file."""
    # TODO: Use any accepted lammps parameters, only harmonic now
    test_angletype = top.angles[0].angle_type
    out_file.write(f"\nAngle Coeffs #{test_angletype.name}\n")
    angle_style_orderTuple = (
        "k",
        "theta_eq",
    )  # this will vary with new angle styles
    param_labels = [
        write_out_parameter_and_units(
            key,
            convert_kelvin_to_energy_units(test_angletype.parameters[key], "kJ"),
            base_unyts,
        )
        for key in angle_style_orderTuple
    ]
    out_file.write("#\t" + "\t".join(param_labels) + "\n")
    angle_types = list(top.angle_types(filter_by=pfilter))
    angle_types.sort(
        key=lambda x: (
            x.member_types[1],
            min(x.member_types[::2]),
            max(x.member_types[::2]),
        )
    )
    for idx, angle_type in enumerate(angle_types):
        out_file.write(
            "{}\t{:7}\t{:7}\t#{:11s}\t{:11s}\t{:11s}\n".format(
                idx + 1,
                *[
                    base_unyts.convert_parameter(
                        convert_kelvin_to_energy_units(
                            angle_type.parameters[key], "kJ"
                        ),
                        cfactorsDict,
                        n_decimals=6,
                        name=key,
                    )
                    for key in angle_style_orderTuple
                ],
                *angle_type.member_types,
            )
        )
    return angle_types


def _write_dihedraltypes(out_file, top, base_unyts, parser, cfactorsDict):
    """Write out dihedrals to LAMMPS file."""
    test_dihedraltype = top.dihedrals[0].dihedral_type
    out_file.write(f"\nDihedral Coeffs #{test_dihedraltype.name}\n")
    param_labels0 = parser(test_dihedraltype)  # tuple (paramsList, params_namesList)

    if isinstance(
        param_labels0[0][0], list
    ):  # check for parsing out multiple instances from the dihedral
        param_labels = [
            write_out_parameter_and_units(
                name, convert_kelvin_to_energy_units(param, "kJ"), base_unyts
            )
            for param, name in zip(param_labels0[0][0], param_labels0[1])
        ]
    else:
        param_labels = [
            write_out_parameter_and_units(
                name, convert_kelvin_to_energy_units(param, "kJ"), base_unyts
            )
            for param, name in zip(param_labels0[0], param_labels0[1])
        ]
    out_file.write("#\t" + "\t".join(param_labels) + "\n")
    indexList = list(top.dihedral_types(filter_by=pfilter))
    index_membersList = [
        (dihedral_type, sort_by_types(dihedral_type)) for dihedral_type in indexList
    ]
    index_membersList.sort(key=lambda x: ([x[1][i] for i in [1, 2, 0, 3]]))
    # handle variable lengths for parameters
    base_msg = "{}\t"  # handles index
    end_msg = "# {}\t{}\t{}\t{}\n"

    if (
        parser.__name__ == "parse_opls_style_dihedral"
    ):  # one opls parameter per dihedral type
        dihedral_typesList = []
        for idx, (dihedral_type, members) in enumerate(index_membersList):
            param_labels = parser(dihedral_type)
            variable_msg = "{:8}\t" * len(param_labels[1])
            full_msg = base_msg + variable_msg + end_msg
            out_file.write(
                full_msg.format(
                    idx + 1,
                    *[
                        base_unyts.convert_parameter(
                            convert_kelvin_to_energy_units(parameter, "kJ"),
                            cfactorsDict,
                            n_decimals=6,
                            name=parameterStr,
                        )
                        for parameter, parameterStr in zip(*parser(dihedral_type))
                    ],
                    *members,
                )
            )
            dihedral_typesList.append(dihedral_type)

    elif parser.__name__ == "parse_charmm_style_dihedral":
        ndecimalsDict = {"k": 6, "n": 0, "phi_eq": 0, "weights": 1}
        idx = 0
        dihedral_typesList = []
        for dihedral_type, members in index_membersList:
            parameter_termList, parameterStrList = parser(dihedral_type)
            variable_msg = "{:8}\t" * len(parameterStrList)
            full_msg = base_msg + variable_msg + end_msg
            for parameter_terms in parameter_termList:  # list of params on each line
                out_file.write(
                    full_msg.format(
                        idx + 1,
                        *[
                            base_unyts.convert_parameter(
                                convert_kelvin_to_energy_units(parameter, "kJ"),
                                cfactorsDict,
                                n_decimals=ndecimalsDict[parameterStr],
                                name=parameterStr,
                            )
                            for parameter, parameterStr in zip(
                                parameter_terms, parameterStrList
                            )
                        ],
                        *members,
                    )
                )
                dihedral_typesList.append(
                    dihedral_type
                )  # add dihedral type multiple times if it is layered
                idx += 1
    return dihedral_typesList


def parse_opls_style_dihedral(dihedral_type):
    """Take a dihedral type and list parameters as expected in lammps outputs."""
    parametersList = []
    namesList = ["k1", "k2", "k3", "k4"]
    for k in namesList:
        parametersList.append(dihedral_type.parameters[k])

    return parametersList, namesList


def parse_charmm_style_dihedral(dihedral_type, weightsArray=None):
    """Take a dihedral type and list parameters as expected in lammps outputs."""
    kArray = dihedral_type.parameters["k"].flatten()
    nArray = dihedral_type.parameters["n"].flatten()
    phi_eqArray = dihedral_type.parameters["phi_eq"].flatten()
    if not weightsArray:  # used for amber forcefield weights are 0
        weightsArray = np.zeros(kArray.size) * u.dimensionless
    allParamsList = []
    for a, b, c, d in zip(kArray, nArray, phi_eqArray, weightsArray):
        allParamsList.append([a, b, c, d])
    return allParamsList, ["k", "n", "phi_eq", "weights"]


def _write_impropertypes(out_file, top, base_unyts, parser, cfactorsDict):
    """Write out impropers to LAMMPS file."""
    test_impropertype = top.impropers[0].improper_type
    out_file.write(f"\nImproper Coeffs #{test_impropertype.name}\n")
    param_labels0 = parser(test_impropertype)  # tuple (paramsList, params_namesList)

    if isinstance(
        param_labels0[0][0], list
    ):  # check for parsing out multiple instances from the dihedral
        param_labels = [
            write_out_parameter_and_units(
                name, convert_kelvin_to_energy_units(param, "kJ"), base_unyts
            )
            for param, name in zip(param_labels0[0][0], param_labels0[1])
        ]
    else:
        param_labels = [
            write_out_parameter_and_units(
                name, convert_kelvin_to_energy_units(param, "kJ"), base_unyts
            )
            for param, name in zip(param_labels0[0], param_labels0[1])
        ]
    out_file.write("#\t" + "\t".join(param_labels) + "\n")
    indexList = list(top.improper_types(filter_by=pfilter))
    index_membersList = [
        (improper_type, sort_by_types(improper_type)) for improper_type in indexList
    ]
    index_membersList.sort(key=lambda x: ([x[1][i] for i in [0, 1, 2, 3]]))
    # handle variable lengths for parameters
    base_msg = "{}\t"  # handles index
    end_msg = "# {}\t{}\t{}\t{}\n"

    ndecimalsDict = {"k": 6, "n": 0, "phi_eq": 0}
    idx = 0
    improper_typesList = []
    for improper_type, members in index_membersList:
        parameter_termList, parameterStrList = parser(improper_type)
        variable_msg = "{:8}\t" * len(parameterStrList)
        full_msg = base_msg + variable_msg + end_msg
        for parameter_terms in parameter_termList:  # list of params on each line
            out_file.write(
                full_msg.format(
                    idx + 1,
                    *[
                        base_unyts.convert_parameter(
                            convert_kelvin_to_energy_units(parameter, "kJ"),
                            cfactorsDict,
                            n_decimals=ndecimalsDict[parameterStr],
                            name=parameterStr,
                        )
                        for parameter, parameterStr in zip(
                            parameter_terms, parameterStrList
                        )
                    ],
                    *members,
                )
            )
            improper_typesList.append(
                improper_type
            )  # add improper type multiple times if it is layered
            idx += 1
    return improper_typesList


def parse_cvff_style_improper(improper_type):
    """Take an improper type and list parameters as expected in lammps outputs."""
    kArray = improper_type.parameters["k"].flatten()
    nArray = improper_type.parameters["n"].flatten()
    phi_eqArray = improper_type.parameters["phi_eq"].flatten()
    allParamsList = []
    for a, b, c in zip(kArray, nArray, phi_eqArray):
        allParamsList.append([a, b, c])
    return allParamsList, ["k", "n", "phi_eq"]


def parse_harmonic_style_improper(improper_type):
    """Take an improper type and list parameters as expected in lammps outputs."""
    kArray = improper_type.parameters["k"].flatten()
    phi_eqArray = improper_type.parameters["phi_eq"].flatten()
    allParamsList = []
    for a, b in zip(kArray, phi_eqArray):
        allParamsList.append([a, b])
    return allParamsList, ["k", "phi_eq"]


def _write_site_data(out_file, top, atom_style, base_unyts, cfactorsDict):
    """Write atomic positions and charges to LAMMPS file.."""
    out_file.write(f"\nAtoms #{atom_style}\n\n")
    extraVarsDict = {}  # dict for extra formatting
    if atom_style == "atomic":
        atom_line = "{index:d}\t{type_index:d}\t{x:.8}\t{y:.8}\t{z:.8}\n"
    elif atom_style == "charge":
        atom_line = "{index:d}\t{type_index:d}\t{charge:.8}\t{x:.8}\t{y:.8}\t{z:.8}\n"
    elif atom_style == "molecular":
        atom_line = (
            "{index:d}\t{moleculeid:d}\t{type_index:d}\t{x:.8}\t{y:.8}\t{z:.8}\n"
        )
    elif atom_style == "full":
        atom_line = "{index:d}\t{moleculeid:d}\t{type_index:d}\t{charge:.8}\t{x:.8}\t{y:.8}\t{z:.8}\n"
    elif atom_style == "full + dipole + sphere":
        extraVarsDict = {
            "mux": 0.0,
            "muy": 0.0,
            "muz": 0.0,
            "radius": 0.0,
            "rmass": 1.0,
        }
        atom_line = "{index:d}\t{type_index:d}\t{x}\t{y}\t{z}\t{moleculeid:d}\t{charge:.8}\t{mux:.8}\t{muy:.8}\t{muz:.8}\t{radius:.8}\t{rmass:.8}\n"

    unique_sorted_typesList = sorted(
        top.atom_types(filter_by=pfilter), key=lambda x: x.name
    )
    unique_sorted_typesList += sorted(  # append virtual types
        {site.virtual_type for site in top.virtual_sites}, key=lambda x: x.name
    )
    for i, site in enumerate(chain(top._sites, top._virtual_sites)):
        if isinstance(site, gmso.Atom):
            position = site.position
            type_index = unique_sorted_typesList.index(site.atom_type) + 1
        elif isinstance(site, gmso.VirtualSite):
            position = site.position()  # callable function
            type_index = unique_sorted_typesList.index(site.virtual_type) + 1
            # set muz to 0.01 to allow for polarizeability of site
            extraVarsDict["muz"] = 0.01

        out_file.write(
            atom_line.format(
                index=i + 1,
                moleculeid=site.molecule.number + 1,  # index is 0-based in GMSO
                type_index=type_index,
                charge=base_unyts.convert_parameter(
                    site.charge,
                    cfactorsDict,
                    n_decimals=6,
                ),
                x=base_unyts.convert_parameter(
                    position[0],
                    cfactorsDict,
                    n_decimals=6,
                ),
                y=base_unyts.convert_parameter(position[1], cfactorsDict, n_decimals=6),
                z=base_unyts.convert_parameter(position[2], cfactorsDict, n_decimals=6),
                **extraVarsDict,
            )
        )
        if extraVarsDict.get("muz"):  # reset muz for non virtual types
            extraVarsDict["muz"] = 0.0


def _angle_order_sorter(angle_typesList):
    return [angle_typesList[i] for i in [1, 0, 2]]


def _dihedral_order_sorter(dihedral_typesList):
    return [dihedral_typesList[i] for i in [1, 2, 0, 3]]


def _improper_order_sorter(improper_typesList):
    return [improper_typesList[i] for i in [0, 1, 2, 3]]


sorting_funcDict = {
    "bonds": None,
    "angles": _angle_order_sorter,
    "dihedrals": _dihedral_order_sorter,
    "impropers": _improper_order_sorter,
}


def _write_conn_data(out_file, top, connStr, sorted_typesList):
    """Write all connections to LAMMPS datafile."""
    out_file.write(f"\n{connStr.capitalize()}\n\n")

    i = 0
    for conn in getattr(top, connStr):
        ctype_members = sort_by_types(getattr(conn, connStr[:-1] + "_type"))
        indexList = [
            ind
            for ind, ele in zip(count(), sorted_typesList)
            if sort_by_types(ele) == ctype_members
        ]
        for index in indexList:
            typeStr = f"{i + 1:<6d}\t{index + 1:<6d}\t"
            sorted_membersList = sort_connection_members(conn, sort_by="index", top=top)
            indexStr = "\t".join(
                [
                    str(top.get_index(member) + 1).ljust(6)
                    for member in sorted_membersList
                ]
            )
            out_file.write(typeStr + indexStr + "\n")
            i += 1


def _try_default_potential_conversions(top, potentialsDict):
    """Take a topology a convert all potentials to the style in potentialDict."""
    for pot_container in potentialsDict:
        containerStr = pot_container[:-1] + "_types"
        if getattr(top, containerStr):
            for potential in potentialsDict[pot_container]:
                top.convert_potential_styles({pot_container: potential})
        elif getattr(top, pot_container):
            raise AttributeError(
                f"Missing parameters in {pot_container} for {top.get_untyped(pot_container)}"
            )


def _default_lj_val(top, source):
    """Generate default lj non-dimensional values from topology."""
    if source in ("length", "energy"):
        parameter = "sigma" if source == "length" else "epsilon"
        potentials = lj_reference_potentials(top)
        if not potentials:
            raise ValueError(
                f"The default lj {source} is the largest {parameter}, which is only "
                "defined when every nonbonded expression of the topology "
                f"{top} is Lennard-Jones. Provide the reference values with "
                "lj_cfactorsDict={'length': ..., 'energy': ...}."
            )
        return copy.deepcopy(max(x.parameters[parameter] for x in potentials))
    elif source == "mass":
        return copy.deepcopy(max([x.mass for x in top.atom_types]))
    elif source == "charge":
        return copy.deepcopy(max([x.charge for x in top.atom_types]))
    else:
        raise ValueError(
            f"Provided {source} for default LJ cannot be found in the topology."
        )


def _identify_dihedral_parser(top, potential_typesDict):
    if not top.dihedral_types:
        return None
    # This is where dihedral_parser should get found
    parserDict = {
        "PeriodicTorsionPotential": parse_charmm_style_dihedral,
        "OPLSTorsionPotential": parse_opls_style_dihedral,
    }
    assert (
        len(potential_typesDict["dihedral_types"]) == 1
    )  # only allowing one potential type atm
    dihedralparser = parserDict[potential_typesDict["dihedral_types"].pop()]
    return dihedralparser


def _identify_improper_parser(top, potential_typesDict):
    if not top.improper_types:
        return None
    # This is where improper_parser should be stored
    parserDict = {
        "PeriodicTorsionPotential": parse_cvff_style_improper,
        "HarmonicTorsionPotential": parse_harmonic_style_improper,
        "HarmonicImproperPotential": parse_harmonic_style_improper,
    }
    assert (
        len(potential_typesDict["improper_types"]) == 1
    )  # only allowing one potential type atm
    improper_parser = parserDict[potential_typesDict["improper_types"].pop()]
    return improper_parser
