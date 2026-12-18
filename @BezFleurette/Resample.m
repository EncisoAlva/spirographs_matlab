function Resample( obj, varargin )

% optional argument
if ~isempty(varargin)
  ExtraOpts = varargin{1};
else
  ExtraOpts = [];
end
if ~isfield( ExtraOpts, 'nPts' )
  ExtraOpts.nPts = ceil( 1/obj.Tol );
end
if ~isfield( ExtraOpts, 'RefCurve' )
  ExtraOpts.RefCurve = 'Marker';
end

% if resampling was done before, use th e high resolution reference
if isempty( obj.BezierPos_OG )
  BezierPos_OG = BezierPos;
  WhCtrPos_OG = WhCtrPos;
  MarkerPos_OG = MarkerPos;
  MarkerAngle_OG = MarkerAngle;
  LocTime_OG = LocTime;
  switch obj.Method
    case 'Ring2'
      MarkerAngleW1Inn_OG = MarkerAngleW2;
      MarkerAngleW2_OG = MarkerAngleW2;
  end
end

% curve will be interpolated with respect to WHAT
switch ExtraOpts.RefCurve
  case 'Marker'
    RefDist    = [0, cumsum(vecnorm(diff(obj.MarkerPos, 1,2),2,1))];
  case 'Bezier'
    RefDist    = [0, cumsum(vecnorm(diff(obj.BezierPos, 1,2),2,1))];
  case 'Wheel'
    RefDist    = [0, cumsum(vecnorm(diff(obj.WhCtrPos, 1,2),2,1))];
end
RefDist_Lo = linspace( 0, RefDist(end), ExtraOpts.nPts );

% containers
obj.BezierPos   = zeros(2, ExtraOpts.nPts);
obj.WhCtrPos    = zeros(2, ExtraOpts.nPts);
obj.MarkerPos   = zeros(2, ExtraOpts.nPts);
obj.MarkerAngle = zeros(1, ExtraOpts.nPts);
obj.LocTime     = zeros(1, ExtraOpts.nPts);
switch obj.Method
  case 'Ring2'
    obj.MarkerAngleW1Inn = zeros(1, ExtraOpts.nPts);
    obj.MarkerAngleW2    = zeros(1, ExtraOpts.nPts);
end

% interpolation
CumDist = [0, cumsum(vecnorm(diff(obj.BezierPos, 1,2),2,1))];
obj.BezierPos(1,:) = interp1(CumDist, obj.BezierPos_OG(1,:), RefDist_Lo, 'linear');
obj.BezierPos(2,:) = interp1(CumDist, obj.BezierPos_OG(2,:), RefDist_Lo, 'linear');

end