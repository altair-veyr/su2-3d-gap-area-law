"""Geometry of the periodic L1 x L2 slice, passed as a parameter (no source substitution).

vertex (x,y) -> id x + L1*y
link h(x,y): (x,y)->(x+1,y), id 2*v ;  link v(x,y): (x,y)->(x,y+1), id 2*v+1
plaquette (x,y) -> id x + L1*y, boundary h(x,y) v(x+1,y) h(x,y+1)^-1 v(x,y)^-1 (counterclockwise)
At each vertex the four legs are E=h(x,y) (outgoing), N=v(x,y) (outgoing),
W=h(x-1,y) (incoming), S=v(x,y-1) (incoming); the four faces are
NE=p(x,y), NW=p(x-1,y), SW=p(x-1,y-1), SE=p(x,y-1).
"""
from functools import cached_property


class Torus:
    def __init__(self, L1, L2):
        assert L1 >= 1 and L2 >= 1
        self.L1, self.L2 = L1, L2
        self.V = L1 * L2
        self.E = 2 * self.V
        self.F = self.V

    def vid(self, x, y):
        return (x % self.L1) + self.L1 * (y % self.L2)

    def xy(self, v):
        return v % self.L1, v // self.L1

    def h(self, x, y):
        return 2 * self.vid(x, y)

    def v(self, x, y):
        return 2 * self.vid(x, y) + 1

    def p(self, x, y):
        return self.vid(x, y)

    @cached_property
    def link_ends(self):
        """link -> (source vertex, target vertex)"""
        out = []
        for l in range(self.E):
            x, y = self.xy(l // 2)
            if l % 2 == 0:
                out.append((self.vid(x, y), self.vid(x + 1, y)))
            else:
                out.append((self.vid(x, y), self.vid(x, y + 1)))
        return out

    @cached_property
    def legs(self):
        """vertex -> (E, N, W, S) link ids"""
        out = []
        for v in range(self.V):
            x, y = self.xy(v)
            out.append((self.h(x, y), self.v(x, y), self.h(x - 1, y), self.v(x, y - 1)))
        return out

    @cached_property
    def corners(self):
        """vertex -> (NE, NW, SW, SE) face ids"""
        out = []
        for v in range(self.V):
            x, y = self.xy(v)
            out.append((self.p(x, y), self.p(x - 1, y), self.p(x - 1, y - 1), self.p(x, y - 1)))
        return out

    @cached_property
    def boundary(self):
        """face -> list of (link, +1 forward / -1 backward) counterclockwise from (x,y)"""
        out = []
        for f in range(self.F):
            x, y = self.xy(f)
            out.append([(self.h(x, y), 1), (self.v(x + 1, y), 1),
                        (self.h(x, y + 1), -1), (self.v(x, y), -1)])
        return out

    @cached_property
    def link_faces(self):
        """link -> (face on its left, face on its right) w.r.t. the link direction."""
        out = []
        for l in range(self.E):
            x, y = self.xy(l // 2)
            if l % 2 == 0:   # h(x,y): left = north face p(x,y), right = south p(x,y-1)
                out.append((self.p(x, y), self.p(x, y - 1)))
            else:            # v(x,y): left = west face p(x-1,y), right = east p(x,y)
                out.append((self.p(x - 1, y), self.p(x, y)))
        return out

    @cached_property
    def cuts(self):
        """Two dual cuts: links h(L1-1, y) for all y (charge 1) and v(x, L2-1) for all x (charge 2)."""
        return ([self.h(self.L1 - 1, y) for y in range(self.L2)],
                [self.v(x, self.L2 - 1) for x in range(self.L1)])

    def sector(self, labels):
        c1 = sum(labels[l] for l in self.cuts[0]) % 2
        c2 = sum(labels[l] for l in self.cuts[1]) % 2
        return c1 + 2 * c2

    @cached_property
    def tree(self):
        """A spanning tree (list of links): h(x,0) for x<L1-1 and v(x,y) for y<L2-1."""
        t = [self.h(x, 0) for x in range(self.L1 - 1)]
        t += [self.v(x, y) for x in range(self.L1) for y in range(self.L2 - 1)]
        assert len(t) == self.V - 1
        return t

    def translate(self, labels, xs, dx, dy):
        """Translate a state (link labels, vertex labels) by (dx,dy)."""
        nl = [0] * self.E
        for l, n in enumerate(labels):
            x, y = self.xy(l // 2)
            nl[2 * self.vid(x + dx, y + dy) + (l % 2)] = n
        nx = [0] * self.V
        for v, xv in enumerate(xs):
            x, y = self.xy(v)
            nx[self.vid(x + dx, y + dy)] = xv
        return tuple(nl), tuple(nx)
