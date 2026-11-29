classdef BezBouquet < handle
  properties
    nCurves
    Curve
    %
    HasRefBez
    %
    DebugFig
    %
    VidoFormat
    VideoOrientation
    VideoRatio
    LineWidth
    WhoIsCenter
    TimeRefCurve
    AddDateTimeIndex
  end

  methods
    %%%  CONSTRUCTORS  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    function obj = BezBouquet( varargin )
      if length(varargin, 2) > 0
        if length(varargin, 2) == 1
          % only on curve is given
          obj.nCurves = 1;
          obj.Curve = { varargin{1} };
          obj.HasRefBez = [true]
        length(varargin, 2) > 1
          % loop over named parameters
          % to be coded later
        else
          % empty object
          obj.nCurves = 0;
          obj.Curve = { };
          obj.HasRefBez = [];
        end
      end
      %
      obj.DebugFig = true;
      %
      % default video parameters
      % video parameters
      obj.VidoFormat = 'mp4';
      obj.VideoOrientation = 'in';
      obj.VideoRatio = 16/9;
      obj.LineWidth = 2;
      obj.WhoIsCenter = 1;
      obj.TimeRefCurve = 'Average';
      %obj.TimeRefCurve = 'Wheel';
      %obj.TimeRefCurve = 'Marker';
      %obj.TimeRefCurve = 'Avg_MarkerBezier';
      obj.AddDateTimeIndex = true;
    end
    %%%  METHODS ; OUTPUT = NO   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    AddFleurette( obj, Curve, ExtraOpts )
    MergeBouquet( obj, obj_other )
    %ProcessBouquet( obj )
    MakeVideo( obj, VidName, VideoOpts, varargin )
    %
    PlotBouquet( obj )
    %%%  METHODS ; OUTPUT = YES  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  end
  methods (Static)
  end
end



