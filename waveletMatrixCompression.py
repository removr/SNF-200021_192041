"""
This file is part of the project 'Adaptive Boundary Element Methods Using
Anisotropic Wavelets', supported by the Swiss National Science Foundation
under grant agreement no. 200021_192041.

Matrix compression function in Python
"""


import sys
sys.path.insert(0, './lib')

import numpy as np
from numpy.linalg import norm

import awCompression as awc


"""
Compress a matrix blockwise

Input:
   A: 			matrix do be compressed, size 2^(2J) x 2^(2J)
   J: 			maximal level
   q: 			operator order
   dp: 			compression parameter > d order of wavelets
   dt: 			number of vanishing moments
   beta: 		bandwidth parameter
   kappa: 		compression parameter > 0
   doFirst:		bool, indicets whether first and 4/3 compression should be performed, optional
   doSecond:	bool, indicets whether 5/3 and second compression should be performed, optional
"""
def waveletMatrixCompression(A, J, q, dp, dt, beta, kappa, doFirst=True, doSecond=True):
    # get the multiindices
    js, sizes, starts = awc.getJs(J)
    M = np.shape(js)[1]

    B = np.zeros(np.shape(A), order='F') # keep compatibility with MATLAB


    # advance blockwise
    for l in range(M):
        for k in range(M):
            Block = np.array(A[starts[k] : starts[k]+sizes[k], 
                               starts[l] : starts[l]+sizes[l]], order='F')

            js_sort = np.sort([js[0,k], js[1,k], js[0,l], js[1,l]])

            sigma = 2*J*(dp-q) - dp*(norm(js[:,k], ord=np.inf) + norm(js[:,l], ord=np.inf)) + \
                    kappa*(2*norm(js[:,k], ord=np.inf) + 2*norm(js[:,l], ord=np.inf) - np.sum(js_sort))

            # first compression
            if doFirst:
                Bs = np.zeros(3)
                Bs[0] = np.maximum(np.power(2.0, -js_sort[0]), \
                        np.power(2.0, (sigma - dt*(norm(js[:,k], ord=1) + norm(js[:,l], ord=1)))/(2*q + 4*dt)))
                Bs[1] = np.maximum(np.power(2.0, - np.minimum(js[0,k], js[0,l])), \
                        np.power(2.0, (sigma - dt*(js_sort[2] + js_sort[3]) - np.minimum(js[1,k], js[1,l]))/(1 + 2*q + 2*dt)))
                Bs[2] = np.maximum(np.power(2.0, -np.minimum(js[1,k], js[1,l])), \
                        np.power(2.0, (sigma - dt*(js_sort[2] + js_sort[3]) - np.minimum(js[0,k], js[0,l]))/(1 + 2*q + 2*dt)))

                Block = awc.firstCompression(Block, Bs, beta, js[:,k], js[:,l])

            # second compression 
            if doSecond:
                Bs = np.zeros(4)
                Bs[0] = np.power(2.0, (sigma - dt*(np.maximum(js[0,k], js[0,l]) + np.maximum(js[1,k], js[1,l])) \
                        - js_sort[0])/(1 + 2*q + 2*dt))
                Bs[1] = np.power(2.0, (sigma - dt*(np.maximum(js[0,k], js[0,l]) + np.maximum(js[1,k], js[1,l])) \
                        - js_sort[0])/(1 + 2*q + 2*dt))
                Bs[2] = np.power(2.0, (sigma - dt*(np.maximum(js[0,k], js[0,l]) + np.maximum(js[1,k], js[1,l])) \
                        - np.minimum(js[1,k], js[1,l]))/(1 + 2*q + 2*dt))
                Bs[3] = np.power(2.0, (sigma - dt*(np.maximum(js[0,k], js[0,l]) + np.maximum(js[1,k], js[1,l])) \
                        - np.minimum(js[0,k], js[0,l]))/(1 + 2*q + 2*dt))

                Block = awc.secondCompression(Block, Bs, beta, js[:,k], js[:,l])

            B[starts[k] : starts[k]+sizes[k],
              starts[l] : starts[l]+sizes[l]] = Block

    return B

