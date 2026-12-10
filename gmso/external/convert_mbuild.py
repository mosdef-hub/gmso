"""Convert to and from an mbuild.Compound."""

import mbuild as mb
import numpy as np
import unyt as u
from boltons.setutils import IndexedSet
from unyt import Unit

from gmso.abc.abstract_site import Molecule, Residue
from gmso.core.atom import Atom
from gmso.core.bond import Bond
from gmso.core.box import Box
from gmso.core.element import element_by_symbol
from gmso.core.topology import Topology
from gmso.exceptions import GMSOError
from gmso.utils.io import has_mbuild

if has_mbuild:
    import mbuild as mb

import logging

logger = logging.getLogger(__name__)


def from_mbuild(
    compound: "mb.Compound",
    box: "mb.Box | None" = None,
    search_method=element_by_symbol,
    parse_label: bool = True,
    custom_groups=None,
    infer_elements: bool = False,
) -> Topology:
    """Convert an mbuild.Compound to a gmso.Topology.

    This conversion makes the following assumptions about the inputted `Compound`:

        * All positional and box dimension values in compound are in nanometers.

        * The hierarchical structure of the Compound will be flattened and translated to labels\
         in GMSO Sites. The directly supported labels include `Site.group`,\
        `Site.molecule_name`, and `Site.residue_name`.

            * `group` is determined as te second-highest level Compound and is automatically generated;\
            * `molecule` is determined by traversing through\
            hierarchy of the mb.Compound, starting from the particle level, until the lowest\
            independent mb.Compound is reached (determined as an mb.Compound that does not have\
            any bond outside its boundary);
            * `residue` is the `mb.Compound` level right above particle level.
            * `molecule` and `residue` take the format of (name, index), where the latter can be used\
            to distinguish between molecule/residue of the same name. These two labels are only generated\
            if parse_label=True.

        * Only `Bonds` are added for each bond in the `Compound`. If `Angles`\
          and `Dihedrals` are desired in the resulting `Topology`, they must be\
          added separately from this function.

    Parameters
    ----------
    compound : mbuild.Compound
        mbuild.Compound instance that need to be converted
    box : mbuild.Box, optional, default=None
        Box information to be loaded to a gmso.Topology
    search_method : function, optional, default=element_by_symbol
        Searching method used to assign element from periodic table to particle site.
        The information specified in the `search_method` argument is extracted
        from each `Particle`'s `name` attribute.
        Valid functions are element_by_symbol, element_by_name,
        element_by_atomic_number, and element_by_mass, which can be imported
        from `gmso.core.element`
    parse_label : bool, optional, default=True
        Option to parse hierarchy info of the compound into system of top label,
        including, group, molecule and residue labels.
    custom_groups : list or str, optional, default=None
        Allows user to identify the groups assigned to each site in the topology
        based on the compound.name attributes found traversing down the hierarchy. Be
        sure to supply names such that every particle will be pass through one
        matching name on the way down from compound.children. Only the first match
        while moving downwards will be assigned to the site. If parse_label=False,
        this argument does nothing.
    infer_elements : bool, default=False
        Allows the reader to try to load element info from the mbuild Particle.name
        instead of only from the populated Particle.element

    Returns
    -------
    top : gmso.Topology
    """
    msg = "Argument compound is not an mbuild.Compound"
    assert isinstance(compound, mb.Compound), msg
    msg = "Compound is not a top level compound. Make a copy to pass to the `compound` \
    argument that has no parents"
    assert not compound.parent, msg

    top = Topology()
    top.typed = False

    site_map = {
        particle: {
            "site": None,
            "residue": None,
            "molecule": None,
            "group": None,
        }
        for particle in compound.particles()
    }
    if parse_label:
        _parse_molecule_residue(site_map, compound)
        _parse_group(site_map, compound, custom_groups)

    # Use site map to apply Compound info to Topology.
    for part in compound.particles():
        site = _parse_site(site_map, part, search_method, infer_element=infer_elements)
        top.add_site(site)

    for b1, b2, border in compound.bonds(return_bond_order=True):
        assert site_map[b1]["site"].molecule == site_map[b2]["site"].molecule
        new_bond = Bond(
            connection_members=[site_map[b1]["site"], site_map[b2]["site"]],
            bond_order=border["bond_order"],
        )
        top.add_connection(new_bond, update_types=False)

    if box:
        top.box = from_mbuild_box(box)
    # Assumes 2-D systems are not supported in mBuild
    # if compound.periodicity is None and not box:
    else:
        if compound.box:
            top.box = from_mbuild_box(compound.box)
        else:
            top.box = from_mbuild_box(compound.get_boundingbox())
    top.periodicity = compound.periodicity

    return top


def to_mbuild(topology: Topology, infer_hierarchy: bool = True) -> "mb.Compound":
    """Convert a :class:`~gmso.Topology` to an ``mbuild.Compound``.

    Parameters
    ----------
    topology : gmso.Topology
        The topology to convert.
    infer_hierarchy : bool, optional, default=True
        When ``True``, reconstruct the mBuild hierarchy from the
        ``molecule`` and ``residue`` labels on each site.

    Returns
    -------
    mbuild.Compound
        A Compound whose particles correspond to the sites in *topology*.
    """
    msg = "Argument topology is not a Topology"
    assert isinstance(topology, Topology), msg

    compound = mb.Compound()
    if topology.name is Topology().name:
        compound.name = "Compound"
    else:
        compound.name = topology.name

    particle_map = {}
    if not infer_hierarchy:
        particle_list = []
        for site in topology.sites:
            particle = _parse_particle(particle_map=particle_map, site=site)
            particle_list.append(particle)
        compound.add(particle_list)

    else:
        has_residue_attrs = hasattr(compound, "residue_number")
        chains = {}
        top_level = []
        for molecule_tag in topology.unique_site_labels(label_type="molecule"):
            residue_dict = {}
            residue_dict_particles = {}

            if molecule_tag:
                sites_iter = topology.iter_sites("molecule", molecule_tag)
            else:
                sites_iter = (site for site in topology.sites if not site.molecule)

            for site in sites_iter:
                particle = _parse_particle(particle_map, site)
                # Try to add the particle to a residue level
                residue_tag = site.residue
                if residue_tag in residue_dict:
                    residue_dict_particles[residue_tag] += [particle]
                else:
                    res_name = (
                        residue_tag.name
                        if residue_tag is not None
                        else "DefaultResidue"
                    )
                    res_comp = mb.Compound(name=res_name)
                    if has_residue_attrs and residue_tag is not None:
                        res_comp.residue_number = residue_tag.number
                        if residue_tag.insertion_code:
                            res_comp.insertion_code = residue_tag.insertion_code
                    residue_dict[residue_tag] = res_comp
                    residue_dict_particles[residue_tag] = [particle]

            for key, item in residue_dict.items():
                item.add(residue_dict_particles[key])
                chain_id = key.chain_id if key is not None else None
                if chain_id:
                    if chain_id not in chains:
                        chain_comp = mb.Compound(name=chain_id)
                        if hasattr(chain_comp, "chain_id"):
                            chain_comp.chain_id = chain_id
                        chains[chain_id] = chain_comp
                        top_level.append(chain_comp)
                    chains[chain_id].add(item)
                else:
                    top_level.append(item)

        compound.add(top_level)
    for connect in topology.bonds:
        compound.add_bond(
            (
                particle_map[connect.connection_members[0]],
                particle_map[connect.connection_members[1]],
            ),
            bond_order=connect.bond_order,
        )

    return compound


def from_mbuild_box(mb_box: "mb.Box") -> "Box | None":
    """Convert an ``mbuild.Box`` to a :class:`~gmso.Box`.

    Parameters
    ----------
    mb_box : mbuild.Box
        The mBuild box to convert.  All lengths must be in nanometers.

    Returns
    -------
    gmso.Box or None
        The converted box, or ``None`` when *mb_box* has zero lengths
        (i.e. no bounding box was set).
    """
    # TODO: Unit tests

    if not isinstance(mb_box, mb.Box):
        raise TypeError("Argument mb_box is not an mBuild Box")

    if np.allclose(mb_box.lengths, [0, 0, 0]):
        logger.info("No box or boundingbox information detected, setting box to None")
        return None

    box = Box(
        lengths=np.asarray(mb_box.lengths) * u.nm,
        angles=np.asarray(mb_box.angles) * u.degree,
    )

    return box


def _parse_particle(particle_map, site):
    """Parse information for a mb.Particle from a gmso.Site and add it to particle map."""
    element = site.element.symbol if site.element else None
    charge = site.charge.in_units(u.elementary_charge).value if site.charge else None
    mass = site.mass.in_units(u.amu).value if site.mass else None

    particle = mb.Compound(
        name=site.name,
        pos=site.position.to_value(u.nm),
        element=element,
        charge=charge,
        mass=mass,
    )
    if site.formal_charge is not None:
        particle.formal_charge = site.formal_charge
    particle_map[site] = particle
    return particle


def _parse_site(site_map, particle, search_method, infer_element=False):
    """Parse information for a gmso.Site from a mBuild.Compound and add it to the site map."""
    pos = particle.xyz[0] * u.nm
    if particle.element:
        ele = search_method(particle.element.symbol)
    else:
        ele = search_method(particle.name) if infer_element else None

    charge = particle.charge * u.elementary_charge if particle.charge else None
    mass = particle.mass * u.amu if particle.mass else None
    site_entry = site_map[particle]

    site = Atom.model_construct(
        name_=particle.name if particle.name else "Atom",
        label_="",
        group_=site_entry["group"],
        molecule_=site_entry["molecule"],
        residue_=site_entry["residue"],
        position_=pos,
        charge_=charge,
        # Compounds from older versions of mBuild have no formal_charge
        formal_charge_=getattr(particle, "formal_charge", None),
        mass_=mass,
        element_=ele,
        atom_type_=None,
        restraint_=None,
    )
    site_entry["site"] = site
    return site


def _parse_molecule_residue(site_map, compound):
    """Parse information necessary for residue and molecule labels when converting from mbuild."""
    bond_graph = compound.bond_graph
    bond_adj = bond_graph.adj
    connected_subgraph = bond_graph.connected_components()
    molecule_tracker = {}
    residue_tracker = {}
    for total_molecule_coun, molecule in enumerate(connected_subgraph):
        if len(molecule) == 1:
            ancestors = [molecule[0]]
        else:
            ancestors = IndexedSet(molecule[0].ancestors())
            for particle in molecule[1:]:
                # This works because particle.ancestors traversed, and hence
                # the lower level will be in the front.
                # The intersection will be left at the end,
                # ancestor of the first particle is used as reference.
                # Hence, this called will return the lowest-level Compound]
                # that is a molecule
                ancestors = ancestors.intersection(IndexedSet(particle.ancestors()))
                if len(ancestors) == 1:
                    break

        molecule_tag = ancestors[0]
        # The duplication is determined solely by name
        if molecule_tag.name in molecule_tracker:
            molecule_tracker[molecule_tag.name] += 1
        else:
            molecule_tracker[molecule_tag.name] = 0
        molecule_number = molecule_tracker[molecule_tag.name]
        molecule_obj = Molecule(name=molecule_tag.name, number=molecule_number)

        for particle in molecule:
            stored_residue = _find_residue(particle)
            if stored_residue is not None:
                residue_tag = stored_residue
                explicit_number = stored_residue.residue_number
            else:
                # A particle with no bonds in the bond graph is its own residue.
                residue_tag = (
                    particle.parent
                    if (particle.parent is not None and bond_adj[particle])
                    else particle
                )
                explicit_number = None

            res_by_name = residue_tracker.get(residue_tag.name)
            if res_by_name is None:
                res_by_name = {}
                residue_tracker[residue_tag.name] = res_by_name

            res_obj = res_by_name.get(residue_tag)
            if res_obj is None:
                residue_number = (
                    explicit_number
                    if explicit_number is not None
                    else len(res_by_name)
                )
                res_obj = Residue(
                    name=residue_tag.name,
                    number=residue_number,
                    chain_id=_find_chain_id(particle),
                    insertion_code=getattr(residue_tag, "insertion_code", None),
                )
                res_by_name[residue_tag] = res_obj

            site_entry = site_map[particle]
            site_entry["residue"] = res_obj
            site_entry["molecule"] = molecule_obj


def _find_residue(particle):
    """Return the nearest ancestor (or particle) with a stored residue_number."""
    for comp in (particle, *particle.ancestors()):
        if getattr(comp, "residue_number", None) is not None:
            return comp
    return None


def _find_chain_id(particle):
    """Return the nearest ancestor (or particle) chain_id, or None."""
    for comp in (particle, *particle.ancestors()):
        chain_id = getattr(comp, "chain_id", None)
        if chain_id is not None:
            return chain_id
    return None


def _parse_group(site_map, compound, custom_groups):
    """Parse group information."""
    if custom_groups:
        if isinstance(custom_groups, str):
            custom_groups = [custom_groups]
        elif not hasattr(custom_groups, "__iter__") or not np.all(
            [isinstance(g, str) for g in custom_groups]
        ):
            raise TypeError(f"Please pass groups {custom_groups} as a list of strings.")
        for part in _traverse_down_hierarchy(compound, custom_groups):
            for particle in part.particles():
                site_map[particle]["group"] = part.name
        try:
            applied_groups = {x["group"] for x in site_map.values()}
            assert applied_groups == set(custom_groups)
        except AssertionError:
            logger.info(
                f"""Not all custom groups ({custom_groups}, is are being used when
            traversing compound hierachy. Only {applied_groups} are used.)"""
            )
    elif not compound.children or not np.any(
        [len(c.children) for c in compound.children]
    ):
        for particle in compound.particles():
            site_map[particle]["group"] = compound.name
    else:  # set compund name to se
        for child in compound.children:
            for particle in child.particles():
                site_map[particle]["group"] = child.name


def _traverse_down_hierarchy(compound, group_names):
    if compound.name in group_names:
        yield compound
    elif compound.children:
        for child in compound.children:
            yield from _traverse_down_hierarchy(child, group_names)
    else:
        raise GMSOError(
            f"""A particle named {compound.name} cannot be associated with the
        custom_groups {group_names}. Be sure to specify a list of group names that will cover
        all particles in the compound. This particle is one level below {compound.parent.name}."""
        )
