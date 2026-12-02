"""
This file is part of the project 'Adaptive Boundary Element Methods Using
Anisotropic Wavelets', supported by the Swiss National Science Foundation
under grant agreement no. 200021_192041.

Matrix visualisation function in Python
"""

import numpy as np
import matplotlib.pyplot as plt

# Visualises the matrix S in a log10 colour scale
# with a zero in the end and a 1 in the beginning for normalisation
# Slower but more precise than vismat2
def vismat(S):
    T = S.copy()
    T[0, 0] = 1
    T[-1, -1] = 0
    T = np.log10(np.abs(T)+np.finfo(float).eps);
    plt.pcolor(T, cmap='jet', shading='flat');
    plt.colorbar();
    plt.gca().invert_yaxis()
    plt.show()


# Visualises the matrix S in a log10 colour scale.
# Faster but less precise than vismat
def vismat2(S):
    T = np.log10(np.abs(S)+np.finfo(float).eps);
    n = T.min()
    T = T-n*np.ones(np.shape(T))
    m = T.max()
    plt.imshow(256/m*T, cmap='jet')
    plt.axis('image')
    plt.show()

