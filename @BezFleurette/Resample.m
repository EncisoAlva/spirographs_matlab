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
  obj.BezierPos_OG   = BezierPos;
  obj.WhCtrPos_OG    = WhCtrPos;
  obj.MarkerPos_OG   = MarkerPos;
  obj.MarkerAngle_OG = MarkerAngle;
  obj.LocTime_OG     = LocTime;
  switch obj.Method
    case 'Ring2'
      obj.MarkerAngleW1Inn_OG = MarkerAngleW2;
      obj.MarkerAngleW2_OG    = MarkerAngleW2;
  end
end

% curve will be interpolated with respect to WHAT
switch ExtraOpts.RefCurve
  case 'Marker'
    RefDist = [0, cumsum(vecnorm(diff(obj.MarkerPos_OG, 1,2),2,1))];
  case 'Bezier'
    RefDist = [0, cumsum(vecnorm(diff(obj.BezierPos_OG, 1,2),2,1))];
  case 'Wheel'
    RefDist = [0, cumsum(vecnorm(diff(obj.WhCtrPos_OG,  1,2),2,1))];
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
obj.BezierPos(1,:) = interp1(RefDist, obj.BezierPos_OG(1,:), RefDist_Lo, 'linear');
obj.BezierPos(2,:) = interp1(RefDist, obj.BezierPos_OG(2,:), RefDist_Lo, 'linear');
%
obj.WhCtrPos(1,:) = interp1(RefDist,  obj.WhCtrPos_OG(1,:),  RefDist_Lo, 'linear');
obj.WhCtrPos(2,:) = interp1(RefDist,  obj.WhCtrPos_OG(2,:),  RefDist_Lo, 'linear');
%
obj.MarkerPos(1,:) = interp1(RefDist, obj.MarkerPos_OG(1,:), RefDist_Lo, 'linear');
obj.MarkerPos(2,:) = interp1(RefDist, obj.MarkerPos_OG(2,:), RefDist_Lo, 'linear');
%
obj.MarkerAngle    = interp1(RefDist, obj.MarkerAngle_OG,    RefDist_Lo, 'linear');
%
obj.LocTime        = interp1(RefDist, obj.LocTme_OG,         RefDist_Lo, 'linear');
%
switch obj.Method
  case 'Ring2'
    obj.MarkerAngleW1Inn = interp1(RefDist, obj.MarkerAngleW1Inn_OG, RefDist_Lo, 'linear');
    obj.MarkerAngleW2    = interp1(RefDist, obj.MarkerAngleW2_OG,    RefDist_Lo, 'linear');
end

end