/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * Assembles the multiindices with sizes and starting positions in the last two rows up to level J
 *
 * js, sizes, starts = getJs(J)
 *
 * Input:
 * 		J: 			maximal level
 *
 *	Output:
 *		js: 		(2 x (J+1)^2) matrix containing the levels in a levelwise lexicographic order
 *		sizes:		number of wavelets of level js(:, l) at position l
 *		starts:		index of psi_{js(:, l), 0} at position l
 */

#include <stdlib.h>
#include <string.h>

#include <Eigen/Dense>

#include <pybind11/pybind11.h>
#include <pybind11/eigen.h>

#include "multiindex.h"

namespace py = pybind11;

typedef Eigen::Matrix<int64_t, Eigen::Dynamic, 1> VectorXl;

extern "C" {
	std::tuple<Eigen::MatrixXi, VectorXl, VectorXl> getJs(const unsigned int J) {
		multiindex* inds = assembleAllMultiindices(J);

		const unsigned int M = (J+1)*(J+1);

		Eigen::MatrixXi js(2, M);
		VectorXl sizes(M);
		VectorXl starts(M);

		int* js_ptr = js.data();

		unsigned int k;
		for(k = 0; k < M; k++) {
			js_ptr[2*k] = inds[k].j1;
			js_ptr[2*k+1] = inds[k].j2;
			sizes[k] = inds[k].size;
			starts[k] = inds[k].start;
		}

		free(inds);

		return std::make_tuple(js, sizes, starts);
	}
}

// wrapper for pybind
void init_getJs(py::module_ &m) {
	m.def("getJs", &getJs, "Assembles all the multiindices in Python format");
}

