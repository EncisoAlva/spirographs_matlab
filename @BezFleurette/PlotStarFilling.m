function PlotStarFilling( obj, ExtraOpts_pre )

% copy for modifications
ExtraOpts = ExtraOpts_pre;

% process colors, due to updates
%obj.ProcessColors()

% optional parameters
if ~isfield(ExtraOpts, 'nStars')
  ExtraOpts.nStars = 5000;
end
if ~isfield( ExtraOpts, 'PicRatio' )
  ExtraOpts.PicRatio = 16/9;
end
if ~isfield( ExtraOpts, 'starRadius' )
  ExtraOpts.starRadius = 0.001;
end
if ~isfield( ExtraOpts, 'DebugFigs' )
  ExtraOpts.DebugFigs = false;
end
if ~isfield( ExtraOpts, 'KeepResult' )
  ExtraOpts.KeepResult = false;
end
if ~isfield( ExtraOpts, 'AddToPrevious' )
  ExtraOpts.AddToPrevious = false;
end

% consider previous instances, if requested
if ExtraOpts.AddToPrevious && ~isempty( obj.StarFillingData )
  ExtraOpts.nStars = ExtraOpts.nStars - size( obj.StarFillingData.coordStar, 2 );
end
% do note make more points if there are already enough
if ExtraOpts.nStars <= 0
  return
end

% low-resolution version of the curve
CumDist      = [0, cumsum(vecnorm(diff(obj.MarkerPos, 1,2),2,1))];
CumDist_Lo   = linspace( 0, CumDist(end), ceil(1/obj.Tol) );
MarkerPos_Lo = zeros(size( CumDist_Lo));
MarkerPos_Lo(1,:) = interp1(CumDist, obj.MarkerPos(1,:), CumDist_Lo, 'linear');
MarkerPos_Lo(2,:) = interp1(CumDist, obj.MarkerPos(2,:), CumDist_Lo, 'linear');

%%
% generate points according to the following algorithm:
% 1. create points uniformly on a square that coers the curve
% 2. consider only points inside the curve
% 3. compute the distance curve-point, if the point is far from the curve,
%    then it is more likely to be removed
% 4. comb the points based on its distance to the curve

% create box containing the curve
Xmin = min(MarkerPos_Lo(1,:));
Xmax = max(MarkerPos_Lo(1,:));
Ymin = min(MarkerPos_Lo(2,:));
Ymax = max(MarkerPos_Lo(2,:));

% parameter
% 1 / the probability that a point will land inside the curve
AreaRatio = (Xmax-Xmin)*(Ymax-Ymin) / polyarea( MarkerPos_Lo(1,:), MarkerPos_Lo(2,:) );

% consider previous instances, if requested
if ExtraOpts.AddToPrevious && ~isempty( obj.StarFillingData )
  nStars_prev = size( ExtraOpts.nStars.coordStars, 2 );
  coordStar = zeros(2, ExtraOpts.nStars);
  coordStar(:, 1:nStars_prev) = ExtraOpts.nStars.coordStars;
  currStar = nStars_prev + 1;
else
  coordStar = zeros(2, ExtraOpts.nStars);
  currStar = 1;
end

% main loop
rng(2026)
WB = waitbar(0,strcat('Generating points...'), ...
  'Name','Spirograph over Bezier curves by Enciso-Alva (2026)');
%
rejectRatio = 1;
while currStar < ExtraOpts.nStars
  BatchSize = ceil( min(AreaRatio * rejectRatio, 5) * ( ExtraOpts.nStars - currStar + 1 ) );
  % 
  if getappdata(WB,'canceling')
    disp('Ended by user.')
    close(v);
    delete(WB)
    break
  end
  % 
  % generate points, filter those inside the curve
  BatchPts = [Xmin; Ymin] + [Xmax - Xmin; Ymax - Ymin] .* rand(2, BatchSize);
  BatchPts = BatchPts( :, inpolygon( ...
    BatchPts(1,:), BatchPts(2,:), MarkerPos_Lo(1,:), MarkerPos_Lo(2,:) ) );
  BatchSize = size(BatchPts, 2);
  %
  % comb points based on their distance to the curve
  distStar = zeros( 1, BatchSize );
  for i = 1:BatchSize
    distStar(i) = min( vecnorm( obj.MarkerPos - BatchPts(:,i), 2, 1 ) );
  end
  probKeep    = 1 - distStar ./ (distStar+ExtraOpts.starRadius);
  BatchPts    = BatchPts( :, rand(1, BatchSize) < probKeep );
  rejectRatio = BatchSize / size(BatchPts, 2);
  BatchSize   = size(BatchPts, 2);
  %
  % add to the curve, discard points if needed
  BatchSize = min( BatchSize, ExtraOpts.nStars-currStar+1 );
  coordStar(:,currStar-1 + (1:BatchSize)) = BatchPts(:, 1:BatchSize);
  %
  currStar = currStar + BatchSize;
  waitbar(min(currStar / ExtraOpts.nStars, 1), WB);
end

% delete waitbar, if it is still around
if exist('WB','var')
  if getappdata(WB,'canceling')
    return
  end
  delete(WB)
end

% check
if ExtraOpts.DebugFigs
figure()
hold on
axis equal
grid on
set(gca,'color', 'k');
plot(MarkerPos_Lo(1,:),MarkerPos_Lo(2,:),'Color','white', 'LineWidth',2)
scatter(coordStar(1,:),coordStar(2,:),3,[48, 133, 194]/255,'filled','o')
end

% fancy options
x0 = min( min(obj.DecorativeBez(1,:)), min(MarkerPos_Lo(1,:)) );
xF = max( max(obj.DecorativeBez(1,:)), max(MarkerPos_Lo(1,:)) );
y0 = min( min(obj.DecorativeBez(2,:)), min(MarkerPos_Lo(2,:)) );
yF = max( max(obj.DecorativeBez(2,:)), max(MarkerPos_Lo(2,:)) );
%
x_ran = xF - x0;
y_ran = yF - y0;
%
if y_ran/x_ran < ExtraOpts.PicRatio
  y_ran_new = x_ran*ExtraOpts.PicRatio;
  y0 = y0 - (y_ran_new - y_ran)/2;
  yF = yF + (y_ran_new - y_ran)/2;
else 
  if y_ran/x_ran > ExtraOpts.PicRatio
    x_ran_new = y_ran/ExtraOpts.PicRatio;
    x0 = x0 - (x_ran_new - x_ran)/2;
    xF = xF + (x_ran_new - x_ran)/2;
  end
end
%
xlim([x0 xF])
ylim([y0 yF])

% the actual figure
figure()
hold on
axis equal
axis off
grid off
set(gca,'color', 'k');
scatter(coordStar(1,:),coordStar(2,:),2,[48, 133, 194]/255,'filled','o')

xlim([x0 xF])
ylim([y0 yF])

if ExtraOpts.KeepResult
  obj.StarFillingData = [];
  obj.StarFillingData.Seed = CurrSeed;
  obj.StarFillingData.coordStar = coordStar;
end

end