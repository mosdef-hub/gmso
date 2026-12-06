"""Operations on molecular topologies."""

from collections.abc import Iterable
from copy import copy

from boltons.setutils import IndexedSet

from gmso.core.topology import Topology


def copy_connections(top: Topology, containers: Iterable[str]) -> Topology:
    """Copy selected connections and their potential types.

    Parameters
    ----------
    top : gmso.Topology
        Source topology.
    containers : iterable of str
        Connection containers to copy, chosen from ``bonds``, ``angles``,
        ``dihedrals``, and ``impropers``.

    Returns
    -------
    gmso.Topology
        A shallow copy with new connections and potential types for the
        selected containers. Sites and unselected containers are shared.
    """
    copied_top = copy(top)
    copied_top._unique_connections = top._unique_connections.copy()
    copied_types = {}
    for container in containers:
        connections = IndexedSet()
        for connection in getattr(top, container):
            copied_connection = copy(connection)
            potential = connection.connection_type
            if potential is not None:
                potential_id = id(potential)
                if potential_id not in copied_types:
                    copied_types[potential_id] = potential.clone(fast_copy=True)
                copied_connection.connection_type = copied_types[potential_id]
            connections.add(copied_connection)
            copied_top._unique_connections[connection.equivalent_members()] = (
                copied_connection
            )
        setattr(copied_top, f"_{container}", connections)
    return copied_top
