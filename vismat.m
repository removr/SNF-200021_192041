%
% This file is part of the project 'Adaptive Boundary Element Methods Using
% Anisotropic Wavelets', supprted by the Swiss National Science Foundation
% under grant agreement no. 200021_192041.
%
% Matrix compression function in MATLAB
%

% Visualises the matrix S in a log10 colour scale.
% Slower but more precise than vismat2
function vismat(S)
	S = log10(abs(S)+eps);
	T = [S,zeros(size(S,1),1);zeros(1,size(S,2)+1)];
	pcolor(T);
	shading flat;
	colorbar;
	colormap(jet);
	axis('ij');
end

