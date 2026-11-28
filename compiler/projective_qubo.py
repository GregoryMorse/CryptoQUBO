"""Integral coordinates for a complement-symmetric Boolean quadratic."""

from itertools import combinations

import numpy as np


def lift_matrix(width, root):
    """Lift a polynomial of z_i=x_i XOR x_root, with zero at x=0.

    Uses z_i z_j=x_i x_j+x_root(1-x_i-x_j) on the Boolean cube.
    All native bounds in this basis are integer linear inequalities.
    The constant is fixed to zero by the prescribed gauge origin.
    """
    if width < 2 or not 0 <= root < width:
        raise ValueError("valid complement root and width required")
    keep = tuple(i for i in range(width) if i != root)
    pairs = {edge:width+k for k,edge in enumerate(combinations(range(width),2))}
    d = len(keep)*(len(keep)+1)//2
    L = np.zeros((width*(width+1)//2+1,d),dtype=np.int64)
    for k,i in enumerate(keep):
        L[i,k] = L[root,k] = 1
        L[pairs[tuple(sorted((i,root)))],k] = -2
    for k,(i,j) in enumerate(combinations(keep,2),len(keep)):
        L[root,k] = L[pairs[i,j],k] = 1
        L[pairs[tuple(sorted((i,root)))],k] = -1
        L[pairs[tuple(sorted((j,root)))],k] = -1
    restriction = [*keep, *(pairs[i,j] for i,j in combinations(keep,2))]
    return L, np.asarray(restriction,dtype=np.int64)


def project_word(word,width,root):
    """Canonical representative (root zero), with its root coordinate deleted."""
    word = int(word)
    if word>>root&1:
        word ^= (1<<width)-1
    return (word & ((1<<root)-1)) | ((word>>(root+1)) << root)
