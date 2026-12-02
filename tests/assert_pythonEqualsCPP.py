"""
This file is part of the project 'Adaptive Boundary Element Methods Using
Anisotropic Wavelets', supported by the Swiss National Science Foundation
under grant agreement no. 200021_192041.

Test to assert the symmetry of the wavelet matrices
"""

import sys
sys.path.insert(0, './lib')

import os
import unittest

import numpy as np
import BEM

class TestSymmetry(unittest.TestCase):
    def test_symmetry(self):
        J = 5 # maximal level
        q = -0.5 # operator order
        dp = 1.1 # parameter > d = 1
        dt = 3 # number of vanishing moments
        beta = 1.0 # bandwidth parameter
        kappa = 0.001 # parameter > 0

        tol = 1e-14 # tolerance for testing

        # test the symmetry of the BEM matrix

        for j in range(3, J+1):
            W = BEM.assembleMatrix(j)
            os.system("./assembleMatrix_txt.out "+str(j))
            W_CPP = np.array(np.loadtxt("BEM_matrix_lvl_"+str(j)+".txt",\
                    delimiter=","), order='F')
            assert np.linalg.norm(W - W_CPP, ord=1) < (2**(j-3))*tol


if __name__=="__main__":
    unittest.main()

