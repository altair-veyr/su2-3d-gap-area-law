"""One trial coefficient per translation orbit on 4², with PSD disk completion."""
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CODE = HERE.parent / "su2-trc4" / "code"


def add_mixed_plaquettes(blocks, disjoint):
    """Add edge-disjoint products with at least one doubled-spin label 2."""
    for fundamental, adjoint in ((0, 2), (2, 1), (1, 2), (3, 1), (2, 2)):
        size = fundamental + adjoint
        states = []
        for faces in combinations(range(len(disjoint)), size):
            if any(q not in disjoint[p] for p, q in combinations(faces, 2)):
                continue
            for high in combinations(faces, adjoint):
                a2 = sum(1 << p for p in high)
                a1 = sum(1 << p for p in faces) ^ a2
                states.append((a1, a2))
        blocks[f"f{fundamental}x1-{adjoint}x2"] = sorted(states)


def split_blocks(blocks, orbit_reps, translate, side):
    result = {}
    disk_kinds = ("disk", "s")
    for name, states in blocks.items():
        disk = states[0][0] in disk_kinds
        for index, (state, size) in enumerate(orbit_reps(states, disk)):
            if disk:
                tag, region, faces, _ = state
                orbit = {(tag, translate(region,x,y), translate(faces,x,y), 0)
                         for x in range(side) for y in range(side)}
            else:
                first, second = state
                orbit = {(translate(first,x,y), translate(second,x,y))
                         for x in range(side) for y in range(side)}
            assert len(orbit) == size
            result[f"{name}/{index}"] = sorted(orbit)
    assert all(sorted(s for key, orbit in result.items() if key.split("/")[0] == name
                      for s in orbit) == sorted(states) for name, states in blocks.items())
    return result


def quotient(mat, vector, denom, names, disk):
    face_ids = [i for i, name in enumerate(names) if not disk[name]]
    disk_ids = [i for i, name in enumerate(names) if disk[name]]
    face = sum(vector[i]*mat[i,j]*vector[j] for i in face_ids for j in face_ids)
    mixed = sum(vector[i]*mat[i,j]*vector[j] for i in face_ids for j in disk_ids)
    assert face.lo > 0
    return (face+2*mixed+mixed**2/face)/denom


def grouped_trial(names, mat, norms, numeric):
    """Lift the broad-block eigentrial, then also evaluate a split eigentrial."""
    import numpy as np
    keys = list(dict.fromkeys(name.split("/")[0] for name in names))
    groups = [keys.index(name.split("/")[0]) for name in names]
    compression = np.eye(len(keys))[groups]
    grouped_norms = np.sqrt(norms@compression)
    grouped_matrix = compression.T@numeric@compression
    grouped_matrix /= grouped_norms[:,None]*grouped_norms
    trial = np.linalg.eigh(grouped_matrix)[1][:,-1]/grouped_norms
    return trial[groups]


if __name__ == "__main__":
    sys.path[:0] = [str(CODE), str(HERE.parent / "su2-beta")]
    source_path = CODE / "double8.py"
    source = source_path.read_text()
    unsplit = "--unsplit" in sys.argv
    if unsplit:
        sys.argv.remove("--unsplit")
    for before, after in (
        ("SIDE = 8\n", "SIDE = 4\n"),
        ("    dsk = disks()", "    add_mixed_plaquettes(blocks, disjoint)\n    dsk = disks()"),
        ('if dname == "s":', 'if dname.split("/")[0] == "s":'),
        ("    names = list(blocks)", "    blocks = split_blocks(blocks, orbit_reps, translate, SIDE)\n    names = list(blocks)"),
        ("    ray = (v @ mat @ v)/denom", "    ray = quotient(mat, v, denom, names, disk)"),
        ('        print("blocks", {n: len(blocks[n]) for n in names}, "time %.1f" % (time.time()-t0))',
         '        print("translation orbits", len(names), "time %.1f" % (time.time()-t0))'),
        ('        print("coeffs", {n: float(x) for n, x in zip(names, q)})', ""),
    ):
        if unsplit and before == "    names = list(blocks)":
            continue
        assert source.count(before) == 1
        source = source.replace(before, after)
    if not unsplit:
        marker = "    ray = quotient(mat, v, denom, names, disk)"
        source = source.replace(marker, marker + """
    lifted = grouped_trial(names, mat, norms, numeric)
    lifted = np.array([ar.I(Fraction(round(float(x/lifted[0])*scale), scale))
                       for x in lifted], dtype=dtype)
    lifted_norm = sum(int(n)*x*x for n,x in zip(norms,lifted))
    lifted_ray = quotient(mat, lifted, lifted_norm, names, disk)
    ray = max(ray, lifted_ray, key=lambda x: X.endpoint(x, "lo"))""")
    exec(compile(source, str(source_path), "exec"), globals())
