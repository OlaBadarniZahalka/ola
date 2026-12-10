function [pks, locs, widths, proms] = findpeaks(y, x)
% Stand-in for the Signal Processing Toolbox findpeaks(y,x) with default
% options, only for MARA_extract_time_freq_features.m:
%  - peaks: samples higher than both neighbours (first sample of a flat top);
%    end points are never peaks
%  - prominence: height above the higher of the two bases, each base being
%    the minimum between the peak and the nearest higher sample on that side
%    (or the signal end)
%  - width: at half prominence, between the linearly interpolated crossings
%    of the reference line inside the base interval
y = y(:)'; n = numel(y);
if nargin < 2, x = 1:n; end
x = x(:)';
pks = []; locs = []; widths = []; proms = [];
i = 2;
while i <= n-1
    if y(i) > y(i-1)
        j = i;                                  % walk over a flat top
        while j < n && y(j+1) == y(i), j = j + 1; end
        if j < n && y(j+1) < y(i)
            p = i;
            % left interval: back to the nearest higher sample or the start
            L = p; while L > 1 && y(L-1) <= y(p), L = L - 1; end
            % right interval: on to the nearest higher sample or the end
            R = j; while R < n && y(R+1) <= y(p), R = R + 1; end
            [lmin, li] = min(y(L:p));  iLB = L + li - 1;
            [rmin, ri] = min(y(p:R));  iRB = p + ri - 1;
            base = max(lmin, rmin);
            prom = y(p) - base;
            ref = y(p) - prom/2;
            k = p; while k > iLB && y(k) > ref, k = k - 1; end
            xL = interp_x(x, y, k, k+1, ref);
            k = p; while k < iRB && y(k) > ref, k = k + 1; end
            xR = interp_x(x, y, k-1, k, ref);
            pks(end+1) = y(p); locs(end+1) = x(p); %#ok<AGROW>
            proms(end+1) = prom; widths(end+1) = xR - xL; %#ok<AGROW>
        end
        i = j + 1;
    else
        i = i + 1;
    end
end
end

function xc = interp_x(x, y, a, b, ref)
if y(a) == y(b)
    xc = x(a);
else
    xc = x(a) + (ref - y(a)) * (x(b) - x(a)) / (y(b) - y(a));
end
end
