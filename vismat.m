%
% This file is part of the project 'Adaptive Boundary Element Methods Using
% Anisotropic Wavelets', supported by the Swiss National Science Foundation
% under grant agreement no. 200021_192041.
%
% Matrix visualisation function in MATLAB
%

% Visualises the matrix S in a log10 colour scale
% with a zero in the end and a 1 in the beginning for normalisation
% Slower but more precise than vismat2
function vismat(S)
	T = S;
	T(end, end) = 0;
	T(1, 1) = 1;
	T = log10(abs(T)+eps);
	pcolor(T);
	shading flat;
	colorbar;
	colormap(jet);
	axis('ij');
end

