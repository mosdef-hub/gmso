"""Internal flat-array backing store for gmso.Topology."""

from gmso.core._array_topology.connections import (
    generate_pairs,
    identify_connections,
)
from gmso.core._array_topology.hoomd import store_to_gsd_snapshot
from gmso.core._array_topology.proxies import (
    ConnectionProxy,
    ConnectionView,
    SiteProxy,
    SiteView,
)
from gmso.core._array_topology.store import ArrayTopologyStore

__all__ = [
    "ArrayTopologyStore",
    "ConnectionProxy",
    "ConnectionView",
    "SiteProxy",
    "SiteView",
    "generate_pairs",
    "identify_connections",
    "store_to_gsd_snapshot",
]
