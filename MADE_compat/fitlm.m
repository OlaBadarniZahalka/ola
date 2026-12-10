function lm = fitlm(x, y)
% Minimal stand-in for the Statistics Toolbox fitlm(x,y), only for
% MARA_extract_time_freq_features.m, which uses lm.Residuals.Standardized.
% Ordinary least squares with intercept; standardized residual =
% residual / sqrt(MSE*(1-leverage)), as defined by fitlm.
x = x(:); y = y(:);
n = numel(y);
X = [ones(n,1) x];
b = X \ y;
r = y - X*b;
h = sum((X / (X'*X)) .* X, 2);          % leverage, diag of hat matrix
mse = sum(r.^2) / (n - size(X,2));
lm.Coefficients.Estimate = b;
lm.Residuals.Raw = r;
lm.Residuals.Standardized = r ./ sqrt(mse * (1 - h));
end
