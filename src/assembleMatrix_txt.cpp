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
#include <iostream>

int main(int argc, char *argv[]) {
	using namespace Bembel;
	using namespace Eigen;

	const int J = std::stoi(argv[1]);

	Geometry geometry("square_screen.dat");

	// Build ansatz space 
	AnsatzSpace<LaplaceSingleLayerOperator> ansatz_space(geometry, J, 0);

	// Assemble system matrix 
	DiscreteOperator<MatrixXd, LaplaceSingleLayerOperator> disc_op(ansatz_space);
	disc_op.compute();

	// Write matrix to file
	std::string filename = "BEM_matrix_lvl_" + std::to_string(J) + ".txt";
	std::ofstream file(filename);
	if(!file.is_open()) {
		throw std::runtime_error("Cannot open file " + filename);
	}

	file << std::fixed << std::setprecision(16);

	for (int i = 0; i < disc_op.get_discrete_operator().rows(); i++) {
		for (int j = 0; j < disc_op.get_discrete_operator().cols(); j++) {
			file << (disc_op.get_discrete_operator())(i, j);
			if (j < disc_op.get_discrete_operator().cols() - 1) {
				file << ",";
			}
		}
		file << "\n";
	}

	file.close();

	return 0;
}

