%
% This file is part of the project 'Adaptive Boundary Element Methods Using
% Anisotropic Wavelets', supported by the Swiss National Science Foundation
% under grant agreement no. 200021_192041.
%
% Matrix visualisation function in MATLAB
%

% Visualises the matrix S in a log10 colour scale.
% Faster but less precise than vismat
function vismat2(S)
	T = log10(abs(S)+eps);
	n = min(min(T));
	T = T-n*ones(size(T));
	m = max(max(T));
	image(256/m*T);
	colormap(jet);
	axis('ij');
end

