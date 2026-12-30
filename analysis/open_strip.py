"""Finite transverse open strips for periodic planar cells."""


class OpenStrip:
    """Unwrap a periodic cell in the transverse direction without sewing it."""

    def __init__(self, cell, width, transverse_positions=None):
        nv, edges = cell
        if width < 1:
            raise ValueError("strip width must be positive")
        self.period = width * nv
        geometric_order = transverse_positions is not None
        if transverse_positions is None:
            transverse_positions = [float(index) for index in range(nv)]
        if len(transverse_positions) != nv:
            raise ValueError("one transverse position is required per cell vertex")
        self.transverse_positions = tuple(transverse_positions)

        def position(vertex):
            base = vertex % self.period
            _, transverse = divmod(base, width)
            orbit = base // width
            return transverse + self.transverse_positions[orbit], orbit

        def order(frontier):
            return (sorted(frontier, key=position) if geometric_order
                    else list(frontier))

        incoming = [[] for _ in range(self.period)]
        horizon = [0] * self.period
        for transverse in range(width):
            for u, v, dx, dy in edges:
                other = transverse + dx
                if not 0 <= other < width:
                    continue
                left = u * width + transverse
                right = v * width + other + dy * self.period
                left, right = sorted((left, right))
                gap = right - left
                if gap:
                    incoming[right % self.period].append(gap)
                    horizon[left % self.period] = max(
                        horizon[left % self.period], gap)

        self.incoming = incoming
        initial = [
            vertex for vertex in range(-max(horizon), 0)
            if vertex + horizon[vertex % self.period] >= 0
        ]
        if not initial:
            raise ValueError("strip has no longitudinal connections")
        self.initial = order(initial)

        frontier = self.initial.copy()
        self.operations = []
        self.max_frontier = len(frontier)
        for vertex, gaps in enumerate(incoming):
            self.operations.append(("add", ()))
            frontier.append(vertex)
            self.max_frontier = max(self.max_frontier, len(frontier))
            for gap in gaps:
                self.operations.append(
                    ("bond", (frontier.index(vertex - gap),
                              len(frontier) - 1)))
            reordered = order(frontier)
            if reordered != frontier:
                permutation = tuple(frontier.index(old) for old in reordered)
                self.operations.append(("permute", permutation))
                frontier = reordered
            keep = tuple(
                i for i, old in enumerate(frontier)
                if old + horizon[old % self.period] > vertex
            )
            if len(keep) < len(frontier):
                self.operations.append(("keep", keep))
                frontier = [frontier[i] for i in keep]
        if frontier != [vertex + self.period for vertex in self.initial]:
            raise ValueError("open strip does not close after one period")
