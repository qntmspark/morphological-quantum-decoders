"""Finite-radius component rejection for a local tagged recovery policy."""

from dataclasses import dataclass

from .wave import TaggedDecoder


@dataclass(frozen=True)
class ComponentProbe:
    sites: tuple[int, ...]
    oversized: bool
    expanded: int


def probe_component(
    adjacency: dict[int, tuple[int, ...]], root: int, cap: int,
) -> ComponentProbe:
    """Return a component of size <= cap, or a cap+1 witness of oversize."""
    if cap < 1:
        raise ValueError("component cap must be positive")
    seen = {root}
    queue = [root]
    for position, node in enumerate(queue, start=1):
        for neighbor in adjacency[node]:
            if neighbor in seen:
                continue
            queue.append(neighbor)
            seen.add(neighbor)
            if len(queue) > cap:
                return ComponentProbe(tuple(sorted(queue)), True, position)
    return ComponentProbe(tuple(sorted(queue)), False, len(queue))


class BoundedTaggedDecoder(TaggedDecoder):
    """One probe per source; the least source ID emits a small component."""

    def _components(self, neighbors):
        for root in neighbors:
            proposal = probe_component(neighbors, root, self.max_component)
            if proposal.oversized:
                yield (root,), True
            elif root == proposal.sites[0]:
                yield proposal.sites, False
