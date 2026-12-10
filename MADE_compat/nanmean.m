function m = nanmean(x, dim)
% Mean ignoring NaN (stand-in for the Statistics Toolbox function).
if nargin < 2, m = mean(x, 'omitnan'); else, m = mean(x, dim, 'omitnan'); end
end
