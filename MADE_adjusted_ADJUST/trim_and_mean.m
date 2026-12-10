function dato = trim_and_mean(vettore)
% From ADJUST 1.1.1 (Mognon et al., 2011), where it is a local function of
% ADJUST.m and so cannot be called by adjusted_ADJUST.m. Copied unchanged:
% mean after removing the highest 1% of values.
dim = floor(.01*size(vettore,2));
tmp = sort(vettore);
dato = mean(tmp(1:(length(vettore)-dim)));
end
