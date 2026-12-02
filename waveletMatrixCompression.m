%
% This file is part of the project 'Adaptive Boundary Element Methods Using
% Anisotropic Wavelets', supported by the Swiss National Science Foundation
% under grant agreement no. 200021_192041.
%
% Matrix compression function in MATLAB
%

% 
% Compress a matrix blockwise
%
% Input:
%	   A: 			matrix do be compressed, size 2^(2J) x 2^(2J)
%	   J: 			maximal level
%	   q: 			operator order
%	   dp: 			compression parameter > d order of wavelets
%	   dt: 			number of vanishing moments
%	   beta: 		bandwidth parameter
%	   kappa: 		compression parameter > 0
%	   doFirst:		bool, indicets whether first and 4/3 compression should be performed, optional
%	   doSecond:	bool, indicets whether 5/3 and second compression should be performed, optional
%
function A = waveletMatrixCompression(A, J, q, dp, dt, beta, kappa, doFirst, doSecond)
	% set compression bools to true if not specified
	if nargin < 8
		doFirst = true;
		doSecond = true;
	elseif nargin < 9
		doSecond = true;
	end

	% get the multiindices
	[js, sizes, starts] = getJs(J);
	n = size(js, 2);

	% advance blockwise
	for l = 1:n
		for k = 1:n
			Block = A(starts(k)+1 : starts(k)+sizes(k), ...
				starts(l)+1 : starts(l)+sizes(l));

			js_sort = sort([js(1, k), js(2, k), js(1, l), js(2, l)]);
			sigma = 2*J*(dp-q) - dp*(norm(js(:, k), inf) + norm(js(:, l), inf)) + ...
				kappa*(2*norm(js(:, k), inf) + 2*norm(js(:, l), inf) - js_sort*ones(4, 1));

			% first compression
			Bs = zeros(3, 1);
			Bs(1) = max(2^(- js_sort(1)), ...
				2^((sigma - dt*(norm(js(:, k), 1) + norm(js(:, l), 1)))/(2*q + 4*dt)));
			Bs(2) = max(2^(- min(js(1, k), js(1, l))), ...
				2^((sigma - dt*(js_sort(3) + js_sort(4)) - min(js(2, k), js(2, l)))/(1 + 2*q + 2*dt)));
			Bs(3) = max(2^(- min(js(2, k), js(2, l))), ...
				2^((sigma - dt*(js_sort(3) + js_sort(4)) - min(js(1, k), js(1, l)))/(1 + 2*q + 2*dt)));

			if doFirst
				Block = firstCompression(Block, Bs, beta, js(:, k), js(:, l));
			end

			% second compression 
			Bs = zeros(4, 1);
			Bs(1) = 2^((sigma - dt*(max(js(1, k), js(1, l)) + max(js(2, k), js(2, l))) ...
				- js_sort(1))/(1 + 2*q + 2*dt));
			Bs(2) = 2^((sigma - dt*(max(js(1, k), js(1, l)) + max(js(2, k), js(2, l))) ...
				- js_sort(1))/(1 + 2*q + 2*dt));
			Bs(3) = 2^((sigma - dt*(max(js(1, k), js(1, l)) + max(js(2, k), js(2, l))) ...
				- min(js(2, k), js(2, l)))/(1 + 2*q + 2*dt));
			Bs(4) = 2^((sigma - dt*(max(js(1, k), js(1, l)) + max(js(2, k), js(2, l))) ...
				- min(js(1, k), js(1, l)))/(1 + 2*q + 2*dt));

			if doSecond
				Block = secondCompression(Block, Bs, beta, js(:, k), js(:, l));
			end

			A(starts(k)+1 : starts(k)+sizes(k), starts(l)+1 : starts(l)+sizes(l)) = Block;

		end
	end

end

