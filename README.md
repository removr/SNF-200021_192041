<!-- 
This file is part of the project 'Adaptive Boundary Element Methods Using
Anisotropic Wavelets', supprted by the Swiss National Science Foundation
under grant agreement no. 200021_192041.
 
README file 
-->
# SNF-200021_192041
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!--
[![DOI](https://img.shields.io/badge/DOI-10.5281/zenodo.21643800-blue)](https://doi.org/10.5281/zenodo.21643800)
-->
## Description
This repository contains the code created by the project 'Adaptive Boundary Element Methods Using Anisotropic Wavelets', supprted by the Swiss National Science Foundation under grant agreement no. 200021_192041.

For the generation of the BEM matrices, the isogeometric boundary element method library [BEMBEL](https://temf.github.io/bembel/) is used.

## How to use
Note that the Makefile is written for GNU/Linux. If you use a different OS, adapt the Makefile.
1. Install the necessary dependencies (C/C++ compiler, MATLAB, BEMBEL, Eigen)
2. Adapt the Makefile (Paths of the dependencies)
3. Build the binary files
4. Run the file `example_compression.m`
	* This file generates the BEM matrix using the mex interface
	* If this does not work, you can generate the BEM matrix on a maximal level *J* using BEMBEL directly by calling `./assembleMatrix_txt.out J` (replace J by an actual number) and read the matrix in MATLAB
## How to cite
If you use this code, please cite one of the following references:

H. Harbrecht and R. von Rickenbach, *Compression of boundary integral operators discretized by anisotropic wavelet bases*, Numer. Math. 156, pp. 853-899, 2024.
[![doi badge](https://img.shields.io/badge/DOI-10.1007/s00211--024--01403--0-blue)](https://doi.org/10.1007/s00211-024-01403-0)

H. Harbrecht and R. von Rickenbach, *On Sobolev and Besov spaces of hybrid regularity*, Constr. Approx. 63, pp. 893-920, 2026.
[![doi badge](https://img.shields.io/badge/DOI-10.1007/s00365--026--09744--9-blue)](https://doi.org/10.1007/s00365-026-09744-9)

H. Harbrecht and R. von Rickenbach, *On the compressibility of integral operators in anisotropic wavelet coordinates*, IMA J. Numer. Anal., to appear.
[![doi badge](https://img.shields.io/badge/DOI-10.1093/imanum/drag025-blue)](https://doi.org/10.1093/imanum/drag025)

R. von Rickenbach, *Adaptive Boundary Element Methods Using Anisotropic Wavelets*, PhD thesis, Universität Basel, to appear.
