"""Write GSD files from GMSO topologies."""

import logging
from pathlib import Path
from typing import TYPE_CHECKING, Literal

from gmso.external.convert_hoomd import to_gsd_snapshot
from gmso.formats.formats_registry import saves_as
from gmso.utils.io import has_gsd

if TYPE_CHECKING:
    from gmso.core.topology import Topology

__all__ = ["write_gsd"]

logger = logging.getLogger(__name__)

if has_gsd:
    import gsd
    import gsd.hoomd


def _gsd_supports_precision() -> bool:
    """Return True if the installed gsd supports the ``precision`` argument."""
    return int(gsd.version.version.split(".")[0]) >= 5


@saves_as(".gsd")
def write_gsd(
    top: "Topology",
    filename: str | Path,
    base_units: dict | None = None,
    shift_coords: bool = True,
    write_special_pairs: bool = True,
    precision: Literal["single", "double"] = "double",
) -> None:
    """Output a GSD file (HOOMD default data format).

    The GSD binary file format is the native format of HOOMD-blue.  It can be
    used as a starting point for a HOOMD-blue simulation, for trajectory
    analysis, and for visualisation in various tools.

    To write a HOOMD snapshot, see
    :func:`gmso.external.convert_hoomd.to_hoomd_snapshot` and
    :func:`gmso.external.convert_hoomd.to_gsd_snapshot`

    Parameters
    ----------
    top : gmso.Topology
        Typed topology to write.
    filename : str or pathlib.Path
        Path of the output file.
    base_units : dict, optional, default=None
        Dictionary of base units to use when writing the GSD snapshot.
        If ``None``, HOOMD-blue default units are used.
    shift_coords : bool, optional, default=True
        Shift coordinates from ``(0, L)`` to ``(-L/2, L/2)`` if necessary.
    write_special_pairs : bool, optional, default=True
        Write special pair information needed to correctly apply the OPLS
        fudged 1-4 interactions in HOOMD-blue.
    precision : {"single", "double"}, optional, default="double"
        Floating-point precision used when writing the GSD file (requires
        ``gsd >= 5.0`` for ``"double"``; falls back to ``"single"`` with a
        warning on older ``gsd`` versions).

    Returns
    -------
    None
        Writes the GSD snapshot to *filename* in place.

    Notes
    -----
    Force field parameters are not stored in the GSD file.
    You can use GMSO to create the HOOMD force objects. See :func:`gmso.external.convert_hoomd.to_hoomd_forcefield`

    """
    if precision not in ("single", "double"):
        raise ValueError(
            f"Invalid precision {precision!r}. Must be 'single' or 'double'."
        )
    gsd_snapshot = to_gsd_snapshot(
        top=top,
        base_units=base_units,
        shift_coords=shift_coords,
        parse_special_pairs=write_special_pairs,
    )[0]
    if _gsd_supports_precision():
        with gsd.hoomd.open(filename, mode="w", precision=precision) as gsd_file:
            gsd_file.append(gsd_snapshot)
    else:
        if precision == "double":
            logger.warning(
                "Double precision GSD output requires gsd >= 5.0 "
                "(found %s); falling back to single precision.",
                gsd.version.version,
            )
        with gsd.hoomd.open(filename, mode="w") as gsd_file:
            gsd_file.append(gsd_snapshot)
