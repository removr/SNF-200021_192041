"""
This file is part of the project 'Adaptive Boundary Element Methods Using
Anisotropic Wavelets', supported by the Swiss National Science Foundation
under grant agreement no. 200021_192041.

Test to assert the symmetry of the wavelet matrices
"""

import sys
sys.path.insert(0, './lib')

import unittest
import subprocess
import re
from pathlib import Path

import numpy as np
import BEM
import awTransform as awt

from waveletMatrixCompression import waveletMatrixCompression as compress

def get_make_var(makefile, var):
    text = Path(makefile).read_text()
    match = re.search(rf'^\s*{re.escape(var)}\s*[:?]?=\s*(.+)$', text, re.MULTILINE)
    return match.group(1).strip() if match else None

class TestSymmetry(unittest.TestCase):
    def test_matlab(self):
        J = 5 # maximal level
        q = -0.5 # operator order
        dp = 1.1 # parameter > d = 1
        dt = 3 # number of vanishing moments
        beta = 1.0 # bandwidth parameter
        kappa = 0.001 # parameter > 0

        tol = 1e-14 # tolerance for testing

        MATLABCOMMAND = ["for j = 3:",str(J),";"
                "q = ",str(q),";",
                "dp = "+str(dp),";",
                "dt = "+str(dt),";",
                "beta = "+str(beta),";",
                "kappa = "+str(kappa),";",
                "W = assembleMatrix(j);",
                "W = anisoKon(W, j);",
                "W = anisoKon(W', j)';",
                "W = waveletMatrixCompression(W, j, q, dp, dt, beta, kappa);",
                'writematrix(W, "W_compressed_matlab_lvl_"+num2str(j)+".txt");',
                "end;",
                "exit;"]

        # test the symmetry of the BEM matrix
        MATLABROOT = get_make_var("Makefile", "MATLAB")
        subprocess.run([MATLABROOT+"/bin/matlab","-batch","".join(MATLABCOMMAND)])

        for j in range(3, J+1):
            W = BEM.assembleMatrix(j)
            W = awt.anisoKon(W, j)
            W = np.asfortranarray(np.transpose(awt.anisoKon(np.asfortranarray(np.transpose(W)), j)))
            W = compress(W, j, q, dp, dt, beta, kappa)

            W_M = np.array(np.loadtxt("W_compressed_matlab_lvl_"+str(j)+".txt",\
                delimiter=","), order='F')

            assert np.linalg.norm(W - W_M, ord=1) < (2**(j-3))*tol

if __name__=="__main__":
    unittest.main()

