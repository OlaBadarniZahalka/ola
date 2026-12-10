function v = nanvar(x, w, dim)
% Variance ignoring NaN (stand-in for the Statistics Toolbox function).
if nargin < 2 || isempty(w), w = 0; end
if nargin < 3, v = var(x, w, 'omitnan'); else, v = var(x, w, dim, 'omitnan'); end
end
