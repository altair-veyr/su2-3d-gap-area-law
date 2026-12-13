"""Add 4² charged and nonzero-momentum fourth moments to a neutral k=0 trial."""
from fractions import Fraction
from cff2 import Rectangle, eta, ratio, sandwich, states
import numpy as np


def lower_parts(beta):
    lengths = (4,4)
    rectangle = Rectangle(lengths,beta,0)
    basis = states(lengths,1)
    eps = eta(beta)

    def compress(block):
        roots = np.array([(ratio(s[3],beta)**s[4]).sqrt() for s in block],dtype=object)
        return sandwich(rectangle.matrix(block),roots)

    def fourth(matrix):
        squared = matrix@matrix
        return sum(entry**2 for entry in squared.flat)

    neutral = compress([s for s in basis if s[0] == "plaq" and s[3] == 1])
    zero = sum(neutral[0,:])
    assert neutral.shape == (16,16)
    momentum = (fourth(neutral)-zero**4)/(1+eps)**64
    charged = sum(fourth(compress([s for s in basis if s[-1] == c])) for c in (1,2))
    charged /= (1+eps)**64
    return momentum.lower(), charged.lower()


if __name__ == "__main__":
    beta = Fraction(7,4)
    for label, term in zip(("momentum","charged"),lower_parts(beta)):
        print(label,beta,term.fmt(15)[0])
