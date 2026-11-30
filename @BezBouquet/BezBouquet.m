classdef BezBouquet < matlab.mixin.Copyable
  properties
    nCurves
    Curve
    %
    UseBez
    UseWheel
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
    %
    VideoTotalTime
    VideoAfterTime
    VideoBeforeTime
  end

  methods
    %%%  CONSTRUCTORS  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    function obj = BezBouquet( varargin )
      if isempty(varargin)
        % empty object
        obj.nCurves  = 0;
        obj.Curve    = { };
        obj.UseBez   = [];
        obj.UseWheel = [];
      else
        if isscalar(varargin)
          % exactly one curve is given and nothing more
          obj.nCurves  = 1;
          obj.Curve    = { varargin{1} };
          obj.UseBez   = true;
          obj.UseWheel = true;
        else
          % loop over named parameters
          % to be coded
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
      %
      obj.VideoTotalTime  = 30;
      obj.VideoAfterTime  =  7.5;
      obj.VideoBeforeTime =  0;
      %
      obj.BackgroundColor = 'black';
      obj.FillBezier      = false;
      obj.FillBezierColor = 'black'; % non-empty color
      obj.FillMarkerCurve = false;
    end
    %%%  METHODS ; OUTPUT = NO   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    AddFleurette( obj, Curve, ExtraOpts )
    MergeBouquet( obj, obj_other )
    %ProcessBouquet( obj )
    MakeVideo( obj, VidName, varargin )
    UpdateParameters( obj, VideoOpts )
    %
    PlotBouquet( obj )
    %%%  METHODS ; OUTPUT = YES  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  end
  methods (Static)
  end
end



