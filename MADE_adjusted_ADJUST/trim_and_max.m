function dato = trim_and_max(vettore)
% From ADJUST 1.1.1 (Mognon et al., 2011), where it is a local function of
% ADJUST.m and so cannot be called by adjusted_ADJUST.m. Copied unchanged:
% max after removing the highest 1% of values.
dim = floor(.01*size(vettore,2));
tmp = sort(vettore);
dato = max(tmp(1:(length(vettore)-dim)));
end
