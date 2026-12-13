"""Cross-check parity graphs by an independent cycle-space enumeration."""
from collections import Counter
from pathlib import Path
import runpy

from shell4 import geometry


def check_graphs():
    lengths = (2,4)
    lat = geometry(lengths)
    # Face boundaries generate the neutral cycle space, with one relation.
    span = {0}
    for face in range(lat.AREA-1):
        mask = sum(1<<e for e,_ in lat.face_cycle(face))
        assert mask not in span
        span |= {mask^member for member in span}
    generate = runpy.run_path(str(Path(__file__).with_name("purity-cff3.py")))["even_graphs"]
    for energy in (6,8):
        found = Counter()
        for expression in generate(lengths,energy):
            (_, loops), = expression
            all_edges = set()
            for spin, cycle in loops:
                assert spin == 1
                vertices = []
                for index,(edge,sign) in enumerate(cycle):
                    assert edge not in all_edges
                    all_edges.add(edge)
                    ends = lat.link_ends(edge)[::sign]
                    following,following_sign = cycle[(index+1)%len(cycle)]
                    assert ends[1] == lat.link_ends(following)[::following_sign][0]
                    vertices.append(ends[0])
                assert len(vertices) == len(set(vertices))
            assert len(all_edges) == energy
            found[sum(1<<edge for edge in all_edges)] += 1
        assert found == Counter(mask for mask in span if mask.bit_count() == energy)
        print(f"E={energy}, distinct neutral supports={len(found)}",flush=True)


if __name__ == "__main__":
    check_graphs()
