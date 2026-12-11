function VisualProfile( obj )

% number of points per dimension
nPts = 250;

% range of the points
minX = min( obj.MarkerPos(1,:) );
maxX = max( obj.MarkerPos(1,:) );
minY = min( obj.MarkerPos(2,:) );
maxY = max( obj.MarkerPos(2,:) );

dist0 = .80 * max( maxX-minX, maxY-minY );
minX = minX - dist0/2;
maxX = maxX + dist0/2;
minY = minY - dist0/2;
maxY = maxY + dist0/2;

% grid per se
[X, Y] = meshgrid( linspace(minX,maxX, nPts), linspace(minY,maxY, nPts) );
dA = ( X(1,2)-X(1,1) )*( Y(2,1)-Y(1,1) );

% compute the minmal distances
WB = waitbar(0,'Computing minimal distances', ...
  'Name','Spirograph over Bezier curves by Enciso-Alva (2025)');
MinDist = zeros( nPts, nPts );
for xi = 1:nPts
  waitbar(xi/nPts,WB);
  for yi = 1:nPts
    MinDist(xi,yi) = min( vecnorm( [X(xi,yi);Y(xi,yi)] - obj.MarkerPos, 2, 1 ) );
  end
end
if exist('WB','var')
  if getappdata(WB,'canceling')
    return
  end
  delete(WB)
end

% computing the profile
Dist = linspace( 0, dist0, nPts );
Area = zeros(size(Dist));
for i = 1:nPts
  Area(i) = sum( MinDist < Dist(i), 'all' )*dA;
end

figure()
plot(Dist(2:end), diff(Area))
xlabel('Distance to curve')
ylabel('Diff of Area encompassed')

figure()
plot(Dist, Area)
xlabel('Distance to curve')
ylabel('Area encompassed')

end