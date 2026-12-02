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
import awTransform as awt

from waveletMatrixCompression import waveletMatrixCompression as compress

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
        W = BEM.assembleMatrix(J)
        assert np.linalg.norm(W - np.transpose(W), ord=1) < tol

        # test the symmetry of the transformed matrix
        W = awt.anisoKon(W, J)
        W = np.asfortranarray(np.transpose(awt.anisoKon(np.asfortranarray(np.transpose(W)), J)))
        assert np.linalg.norm(W - np.transpose(W), ord=1) < tol

        # test the symmetry of the compressed matrix
        W = compress(W, J, q, dp, dt, beta, kappa)
        assert np.linalg.norm(W - np.transpose(W), ord=1) < tol

if __name__=="__main__":
    unittest.main()

