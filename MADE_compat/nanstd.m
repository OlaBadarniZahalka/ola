function s = nanstd(x, flag, dim)
% Standard deviation ignoring NaN (stand-in for the Statistics Toolbox function).
if nargin < 2 || isempty(flag), flag = 0; end
if nargin < 3, s = std(x, flag, 'omitnan'); else, s = std(x, flag, dim, 'omitnan'); end
end
