#!/usr/bin/env python3
"""RE10: enumeratore indipendente della base neutra sulla fetta 2x2.

Nessun import da certify-ff/ (ne' basis-e10.py ne' shell4.py): la geometria,
i vincoli di singoletto e le molteplicita' sono riscritti qui da zero.

Convenzioni (etichette intere n_e = 2j_e, energia E = somma n_e):
  - vertici v = (x,y) con x,y in {0,1}, v = 2*y + x;
  - link orizzontale  e = 2v   : (x,y) -> (x+1 mod 2, y);
  - link verticale    e = 2v+1 : (x,y) -> (x, y+1 mod 2);
  - un vertice ammette un singoletto sse la somma delle etichette incidenti e'
    pari e 2*max <= somma;
  - la molteplicita' del singoletto a quattro gambe (a,b,c,d) e' il numero di
    spin intermedi j comuni ai due accoppiamenti a coppie (a,b) e (c,d);
  - carica = (parita' della somma lungo la cucitura x)
             + 2*(parita' della somma lungo la cucitura y).

Uso: .venv/bin/python review-e10/basis_count.py [E_max]
"""
import sys
from collections import Counter


def vertices():
    return [(x, y) for y in (0, 1) for x in (0, 1)]


def link_ends():
    """(vertice iniziale, vertice finale) di ogni link.

    Convenzione del motore strand: v = 2*y + x, e = 2*v orizzontale
    (x -> x+1 mod 2), e = 2*v+1 verticale (y -> y+1 mod 2).
    """
    ends = []
    for v in range(4):
        x, y = v % 2, v // 2
        ends.append(((x, y), ((x + 1) % 2, y)))           # e = 2v
        ends.append(((x, y), (x, (y + 1) % 2)))           # e = 2v+1
    return ends


ENDS = link_ends()
LINKS = len(ENDS)                                          # 8
INCIDENT = {v: tuple(e for e, (a, b) in enumerate(ENDS)
                     if a == v or b == v) for v in vertices()}
# Cuciture duali: link orizzontali con x = 1 e link verticali con y = 1.
SEAM = (tuple(e for e in range(LINKS)
              if e % 2 == 0 and ENDS[e][0][0] == 1),       # cucitura x
        tuple(e for e in range(LINKS)
              if e % 2 == 1 and ENDS[e][0][1] == 1))       # cucitura y


def compositions(total, size):
    """Tutte le size-uple di interi non negativi con somma total."""
    if size == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, size - 1):
            yield (first, *rest)


def coupling_range(a, b):
    """Spin interi j ammessi in a (x) b (etichette raddoppiate, j intero)."""
    return range(abs(a - b), a + b + 1, 2)


def mult_pairwise(labels):
    """Molteplicita' del singoletto: |intervallo (a,b) intersecato (c,d)|."""
    a, b, c, d = labels
    left = set(coupling_range(a, b))
    right = set(coupling_range(c, d))
    return len(left & right)


def mult_sequential(labels):
    """Controllo incrociato: fusione sequenziale contando i percorsi a 0."""
    paths = Counter({0: 1})
    for n in labels:
        nxt = Counter()
        for partial, count in paths.items():
            for final in coupling_range(partial, n):
                nxt[final] += count
        paths = nxt
    return paths.get(0, 0)


def singlet_ok(labels):
    s = sum(labels)
    return s % 2 == 0 and 2 * max(labels, default=0) <= s


def configurations(limit):
    """(E, carica, etichette, etichette per vertice) per E <= limit."""
    for energy in range(0, limit + 1, 2):
        for spins in compositions(energy, LINKS):
            per_vertex = []
            for v in vertices():
                labels = tuple(spins[e] for e in INCIDENT[v])
                if not singlet_ok(labels):
                    break
                per_vertex.append(labels)
            else:
                charge = sum((sum(spins[e] for e in seam) % 2) << axis
                             for axis, seam in enumerate(SEAM))
                yield energy, charge, spins, tuple(per_vertex)


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    counts = Counter()       # (E, carica) -> stati
    assigns = Counter()      # (E, carica) -> configurazioni di link
    shell12 = []
    for energy, charge, spins, per_vertex in configurations(max(limit, 12)):
        mults = []
        for labels in per_vertex:
            m = mult_pairwise(labels)
            # controllo incrociato: due metodi indipendenti devono coincidere
            assert m == mult_sequential(labels), labels
            mults.append(m)
        n = 1
        for m in mults:
            n *= m
        counts[energy, charge] += n
        assigns[energy, charge] += 1
        if energy == 12 and charge == 0:
            shell12.append(spins)

    print("E   carica0  carica1  carica2  carica3   totale   config.neutre")
    for energy in range(0, limit + 1, 2):
        row = [counts[energy, c] for c in range(4)]
        print(f"{energy:2d} {row[0]:8d} {row[1]:8d} {row[2]:8d} {row[3]:8d} "
              f"{sum(row):8d} {assigns[energy, 0]:12d}")
    tot = [sum(counts[energy, c] for energy in range(0, limit + 1, 2))
           for c in range(4)]
    print(f"<={limit:2d}{tot[0]:8d} {tot[1]:8d} {tot[2]:8d} {tot[3]:8d} "
          f"{sum(tot):8d}")
    print("E12 configurazioni neutre:", len(shell12))

    # Controllo di parita': nessuna configurazione di energia dispari ammette
    # un singoletto a ogni vertice (somma delle etichette di un colore = E).
    odd = 0
    for energy in range(1, 13, 2):
        for spins in compositions(energy, LINKS):
            if all(singlet_ok(tuple(spins[e] for e in INCIDENT[v]))
                   for v in vertices()):
                odd += 1
    print("configurazioni con E dispari e singoletto a ogni vertice:", odd)

    # Controllo dei 39 stati del trial CFF3/CFF4 letti da temple-e10.py:
    # tutti gli stati neutri con E < 8 piu' le 4 plaquette a spin 2 su E = 8.
    def face_edges(p):
        """Link del bordo della faccia p (x = p%2, y = p//2) su 2x2."""
        x, y = p % 2, p // 2
        horiz = 2*(2*y + x)                       # (x,y)-(x+1,y)
        vert = 2*(2*y + x) + 1                    # (x,y)-(x,y+1)
        horiz_dn = 2*(2*((y+1) % 2) + x)          # (x,y+1)-(x+1,y+1)
        vert_sx = 2*(2*y + (x+1) % 2) + 1         # (x+1,y)-(x+1,y+1)
        return {horiz, vert, horiz_dn, vert_sx}

    trial = 0
    low = 0
    for E, charge, spins, _ in configurations(10):
        if charge != 0:
            continue
        if E < 8:
            trial += 1
            low += 1
        elif E == 8 and any(spins == tuple(2 if e in face_edges(p) else 0
                                           for e in range(LINKS))
                            for p in range(4)):
            trial += 1
    print(f"stati del trial (E<8 piu' le 4 plaquette a spin 2): {trial}"
          f"   (E<8: {low}, plaquette: {trial-low})")
    print(f"stati del residuo Q_10 = 505 - {trial} = {505 - trial}")
    print("temple-e10.py: 'trial terms' e assert 39 stati, residuo 466")


if __name__ == "__main__":
    main()
