function m = nanmedian(x, dim)
% Median ignoring NaN (stand-in for the Statistics Toolbox function).
if nargin < 2, m = median(x, 'omitnan'); else, m = median(x, dim, 'omitnan'); end
end
