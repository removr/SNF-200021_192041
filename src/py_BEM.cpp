/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * Provides a routine to calculate the single layer matrix on the unit square.
 * May be run with BEMBEL, https://temf.github.io/bembel/
 *
 */

#include <Bembel/AnsatzSpace>
#include <Bembel/Geometry>
#include <Bembel/Laplace>
#include <Eigen/Dense>

#include <pybind11/pybind11.h>
#include <pybind11/eigen.h>

namespace py = pybind11;

extern "C" {
	Eigen::MatrixXd assembleMatrix(unsigned int J) {
		using namespace Bembel;
		using namespace Eigen;

		unsigned long long N = (1 << J)*(1 << J);

		// Build ansatz space 
		Geometry geometry("square_screen.dat");
		AnsatzSpace<LaplaceSingleLayerOperator> ansatz_space(geometry, J, 0);

		// Assemble system matrix 
		DiscreteOperator<MatrixXd, LaplaceSingleLayerOperator> disc_op(ansatz_space);
		disc_op.compute();

		return disc_op.get_discrete_operator();

	}
}

PYBIND11_MODULE(BEM, m) {
	m.doc() = "Python bindings for BEM matrix assembly using BEMBEL";
	m.def("assembleMatrix", &assembleMatrix, "Assembles the BEM matrix");
}

