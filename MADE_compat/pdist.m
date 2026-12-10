function d = pdist(X, metric)
% Stand-in for the Statistics Toolbox pdist(X,'euclidean'): distances
% between all row pairs, in the order (1,2), (1,3), then (2,3) and so on
if nargin > 1 && ~strcmpi(metric, 'euclidean')
    error('pdist stand-in: only euclidean is supported');
end
n = size(X,1);
d = zeros(1, n*(n-1)/2);
k = 0;
for i = 1:n-1
    for j = i+1:n
        k = k + 1;
        d(k) = sqrt(sum((X(i,:) - X(j,:)).^2));
    end
end
end
