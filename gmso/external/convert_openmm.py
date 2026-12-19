# ruff: noqa
# Ignore all qa checks as the openMM model is not currently operational
# Make sure to uncomment ruff: noqa once convert_openmm is implemented.
"""Convert to and from an OpenMM Topology or System object."""

import unyt as u

from gmso.utils.io import has_openmm, has_openmm_unit, import_

if has_openmm & has_openmm_unit:
    openmm_unit = import_("openmm.unit")
    from openmm import *
    from openmm.app import *


def to_openmm(topology: "gmso.Topology", openmm_object: str = "topology"):
    """Convert a :class:`~gmso.Topology` to an untyped OpenMM topology or modeller.

    Useful when atom-typing is performed within OpenMM rather than GMSO.
    See https://openmm.org for more information.

    Parameters
    ----------
    topology : gmso.Topology
        The un-typed GMSO topology to convert.
    openmm_object : str, optional, default='topology'
        Target OpenMM object type.  Accepted values: ``'topology'`` or
        ``'modeller'``.

    Returns
    -------
    openmm.app.Topology or openmm.app.Modeller
        The converted OpenMM object.
    """
    openmm_top = app.Topology()

    # Get topology.positions into OpenMM form
    topology.positions.convert_to_units(u.nm)
    value = [i.value for i in topology.positions]
    openmm_pos = openmm_unit.Quantity(value=value, unit=openmm_unit.nanometer)

    chains = {}
    residues = {}
    atom_map = {}

    for site in topology.sites:
        chain_id = site.residue.chain_id if site.residue else None
        if chain_id not in chains:
            chains[chain_id] = (
                openmm_top.addChain(id=chain_id)
                if chain_id is not None
                else openmm_top.addChain()
            )
        chain = chains[chain_id]

        res_key = site.residue
        if res_key not in residues:
            if res_key is not None:
                residues[res_key] = openmm_top.addResidue(
                    name=res_key.name,
                    chain=chain,
                    id=str(res_key.number),
                    insertionCode=res_key.insertion_code or "",
                )
            else:
                residues[res_key] = openmm_top.addResidue(name="RES", chain=chain)
        residue = residues[res_key]

        element = (
            app.Element.getByAtomicNumber(site.element.atomic_number)
            if site.element is not None and site.element.atomic_number
            else None
        )
        atom_map[site] = openmm_top.addAtom(
            name=site.name, element=element, residue=residue
        )

    bond_order_map = {
        1.0: (app.Single, 1),
        2.0: (app.Double, 2),
        3.0: (app.Triple, 3),
        1.5: (app.Aromatic, None),
    }
    for bond in topology.bonds:
        site1, site2 = bond.connection_members
        bond_type, order = bond_order_map.get(bond.bond_order, (None, None))
        openmm_top.addBond(
            atom_map[site1], atom_map[site2], type=bond_type, order=order
        )

    # Set box
    if topology.box is not None:
        box = topology.box
        box.lengths.convert_to_units(u.nanometer)
        lengths = box.lengths.value
        openmm_top.setUnitCellDimensions(lengths)

    if openmm_object == "topology":
        return openmm_top

    else:
        modeller = app.Modeller(openmm_top, openmm_pos)

        return modeller


def to_system(
    topology,
    nonbondedMethod=None,
    nonbondedCutoff=0.8 * u.nm,
    switchDistance=0.6 * u.nm,
    constraints=None,
    rigidWater=True,
    implicitSolvent=None,
    implicitSolventKappa=None,
    implicitSolventSaltConc=0.0 * u.Unit("mol/dm**3"),
    temperature=300 * u.Kelvin,
    soluteDielectric=1.0,
    solventDielectric=78,
    removeCMMotion=True,
    hydrogenMass=None,
    ewaldErrorTolerance=0.0005,
    flexibleConstraints=True,
    verbose=False,
    splitDihedrals=False,
):
    """
    Convert a typed topology object to a typed OpenMM System.  See http://openmm.org for more information.

    Parameters
    ----------
    topology : `Topology` object, default=None
        An untyped topology object.
    nonbondedMethod : cutoff method, optional, default=None
        Cutoff method specified for OpenMM system.
        Options supported are 'NoCutoff', 'CutoffNonPeriodic', 'CutoffPeriodic', 'PME', or Ewald objects from openmm.app.
    nonbondedCutoff : unyt array or float, default=0.8*u.nm
        The nonbonded cutoff must either be a float or a unyt array.
        Float interpreted in units of nm.
    switchDistance : unyt array or float, default=0.6*u.nm
        The distance at which the switching function is turned on for van der waals interactions.
        This is ignored when no cutoff is used, and no switch is used if switchDistance is 0, negative, or greater than the cutoff.
        Float point interpreted in units of nm.
    constraints : 'None', 'app.HBonds', 'app.HAngles', or 'app.AllBonds'
        Type of constraints to add to the System (e.g., SHAKE).
    rigidWater : boolean, optional, default=True
        If True, water is kept rigid regardless of constraint values.
        False value is overriden if constraints is not None
    implicitSolvent : 'None', 'app.HCT', 'app.OBC1', 'app.OBC2', 'app.GBn', 'app.GBn2'. Default=None
        The Generalized Born implicit solvent model to use.
    implicitSolventKappa : 1/distance unyt array or float, default=None
        Debye kappa property related to modeling saltware conditions in GB.
        It should have units of 1/distance (interpreted as 1/nanometers if no units reported).
        A value of 'None' means that kappa will be calculated from implicitSolventSaltConc.
    implicitSolventSaltConc : amount/volume unyt array or float, default=0 moles/Liter (moles/dm^3)
        if implicitSolventKappa is 'None', the kappa will be computed from salt concentration.
        Units should be compatible with mol/L.
    temperature : temperature unyt array or flow, default=300*u.K
        This is only used to compute kappa from implicitySolventSaltConc.
        If not unit given, temperature will be interpreted in units of Kelvin.
    soluteDielectric : float, default=1.0
        The dielectric constant of protein interior used in GB.
    solventDielectric : float, default=78.5
        The dielectric constant of water used in GB
    useSASA : boolean, default=False
        If True, use the ACE non-polar solvation model.
        Otherwise, no SASA-based nonpolar solvation model is used.
    removeCMMotion : boolean, default=True
        If True, the center-of-mass motion will be removed periodically during the simulation.
        If False, it will not.
    hydrogenMass : mass unyt array or float, default=None
        If not None, hydrogen masses will be changed to this mass and the difference subtracted from the attached heavy atom (hydrogen mass repartitioning).
    ewaldErrorTolerance : float, default=0.0005
        When using PME or Ewald, the Ewald parameters will be calculated from this value.
    flexibleConstraints : boolean, optional, default=True
        If False, the energies and forces from the constrained degrees of freedom will NOT be computed.
        If True, they will but those degrees of freedom will *still* be constrained).
    verbose : boolean, optional, default=False
        If True, the progress of this subroutine will be printed to stdout.
    splitDihedrals : boolean, optional, default=False
        If True, the dihedrals will be split into two forces -- propers and impropers.
        This is primarily useful for debugging torsion parameter assignments.

    Returns
    -------
    openmm_system : A typed OpenMM System object

    """

    # TODO: Everything
