function Swap( obj, Permutation )

% double check for degenerate permutations
nSwaps = 1;
idx    = [Permutation(1), zeros(size(Permutation))];
for i = 2:size(Permutation, 2)
  if Permutation(i-1) ~= Permutation(i)
    nSwaps = nSwaps + 1;
    idx(nSwaps) = Permutation(i);
  end
end

% notation: the first and last must be be equal
if idx(nSwaps) == idx(1)
  nSwaps = nSwaps - 1;
end
idx = idx(1:nSwaps);

% in case of an empty vector, do nothing
if size(idx, 2) < 2
  return;
end

% permutations per se
cacheCurve    = obj.Curve{ idx(1) }.MakeCopy();
cacheUseBez   = obj.useBez( idx(1) );
cacheUseWheel = obj.UseWheel( idx(1) );
for i = 2:nSwaps
  obj.Curve{    idx(i-1) } = obj.Curve{    idx(i) }.MakeCopy();
  obj.useBez(   idx(i-1) ) = obj.useBez(   idx(i) );
  obj.UseWheel( idx(i-1) ) = obj.UseWheel( idx(i) );
end
obj.Curve{    idx(end) } = cacheCurve.MakeCopy();
obj.useBez(   idx(end) ) = cacheUseBez;
obj.UseWheel( idx(end) ) = cacheUseWheel;

end