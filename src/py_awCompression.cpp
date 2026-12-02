/*
 * This file is part of the project 'Adaptive Boundary Element Methods Using
 * Anisotropic Wavelets', supported by the Swiss National Science Foundation
 * under grant agreement no. 200021_192041.
 *
 *
 * Wraps the compression routines into a shared pybind module
 *
 */

#include <pybind11/pybind11.h>
#include <pybind11/eigen.h>

namespace py = pybind11;

void init_getJs(py::module_ &m);
void init_firstCompression(py::module_ &m);
void init_secondCompression(py::module_ &m);

PYBIND11_MODULE(awCompression, m) {
	m.doc() = "Python bindings for compression routines";
	init_getJs(m);
	init_firstCompression(m);
	init_secondCompression(m);
}

