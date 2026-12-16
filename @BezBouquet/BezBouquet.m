classdef BezBouquet < matlab.mixin.Copyable
  properties
    nCurves
    Curve
    %
    UseBez
    UseWheel
    Group
    %
    UsingTemplate
    TmpFlr
    TemplateName
    %
    DebugFig
    %
    Tol
    %
    VidoFormat
    VideoOrientation
    VideoRatio
    LineWidth
    TimeRefCurve
    AddDateTimeIndex
    VideoFPS
    %
    BackgroundColor
    FillBezier
    FillBezierColor
    FillMarkerCurve
    nRollWheelAngles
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
        obj.UsingTemplate = false;
        %
        obj.Tol = 0.005;
      else
        if isscalar(varargin)
          inputt = varargin{1};
          switch class(inputt)
            case 'char'
              % template
              obj.nCurves  = 0;
              obj.Curve    = { };
              obj.UseBez   = [];
              obj.UseWheel = [];
              obj.UsingTemplate = false;
              %
              obj.Tol = 0.005;
              %
              obj.UsingTemplate = true;
              obj.TemplateName  = inputt;
              switch obj.TemplateName
                case 'MultipleHoles'
                  obj.TmpFlr = BezFleurette( 'Hole' );
              end
            case 'BezFleurette'
              % exactly one curve is given and nothing more
              obj.nCurves  = 1;
              obj.Curve    = { inputt };
              obj.UseBez   = true;
              obj.UseWheel = true;
              obj.UsingTemplate = false;
              %
              obj.Tol = varargin{1}.Tol;
          end
        else
          % loop over named parameters
          % to be coded
        end
      end
      %
      obj.DebugFig = true;
      %
      % default video parameters
      obj.VidoFormat       = 'mp4';
      obj.VideoOrientation = 'in';
      obj.VideoRatio       = 16/9;
      obj.LineWidth        = 2;
      obj.AddDateTimeIndex = true;
      obj.nRollWheelAngles = 6;
      %
      obj.TimeRefCurve = 'Bezier';
      %obj.TimeRefCurve = 'Average';
      %obj.TimeRefCurve = 'Wheel';
      %obj.TimeRefCurve = 'Marker';
      %obj.TimeRefCurve = 'Avg_MarkerBezier';
      %
      obj.VideoTotalTime  = 30;
      obj.VideoAfterTime  =  7.5;
      obj.VideoBeforeTime =  0;
      obj.VideoFPS        = 30;
      %
      obj.BackgroundColor = 'black';
      obj.FillBezier      = false;
      obj.FillBezierColor = 'black'; % non-empty color
      obj.FillMarkerCurve = false;
      %
      obj.Group = {};
    end
    %%%  METHODS ; OUTPUT = NO   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    AddFleurette( obj, Curve, ExtraOpts )
    MergeBouquet( obj, obj_other )
    AddUsingTemplate( obj )
    %
    %ProcessBouquet( obj )
    MakeVideo( obj, VidName, varargin )
    %
    Swap( obj, Permutation )
    Pop( obj, IDX )
    PopAll( obj )
    AddGroup( obj, Gp_new )
    %
    UpdateVideoParameters( obj, VideoOpts )
    UpdateColor( obj, IDX, ColorVector, varargin )
    %
    UpdateWheel1BezRatio( obj, A, B );
    %
    PlotBouquet( obj )
    %%%  METHODS ; OUTPUT = YES  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  end
  methods (Static)
  end
end



