classdef BezFleurette < matlab.mixin.Copyable
  properties
    Method
    BPath
    OG_BPath
    HPath
    OG_HPath
    %
    Wheel1BezRatio_num
    Wheel1BezRatio_den
    Wheel1BezRatio
    Wheel1MarkerRatio
    %
    Wheel2Radius
    Wheel1Radius_Outer
    Wheel1Radius_Inner
    CtrHoleDist
    %
    Wheel1Radius
    MarkerRadius
    %
    MarkerAngle0
    Shiften
    Halfen
    RemoveCorners_Rolling
    RemoveCorners_NonRolling
    RemoveCorners_Both
    AutoUpdate
    %
    ColorVector
    ColorCycles
    ColorRefCurve
    nColors
    ColorFunc
    Multicolor
    %
    Tol
    CloseTol
    MaxSpins
    WheelRadiusTol
    CloseEnds
    MaxIter
    ChangeOrient
    %
    MinSpins
    %
    DecorativeBez
    DecorativeHole
    %
    BezierPos
    WhCtrPos
    MarkerPos
    MarkerAngle
    LocTime
    MarkerAngleW1Inn
    MarkerAngleW2
    %
    BezierPos_OG
    WhCtrPos_OG
    MarkerPos_OG
    MarkerAngle_OG
    LocTime_OG
    MarkerAngleW1Inn_OG
    MarkerAngleW2_OG
    StarFillingData
    %
    BezBase
    AngBase
    %
    DebugFig
  end

  methods
    %%%  CONSTRUCTORS  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    function obj = BezFleurette( Method )
      obj.Method = Method;
      obj.Tol      = 0.005;
      obj.CloseTol = 0.005;
      obj.WheelRadiusTol = 0.0005;
      obj.MaxSpins = 100;
      obj.MinSpins = 1;
      obj.MaxIter = 20;
      obj.MarkerAngle0 = 0;
      obj.Shiften = 0;
      obj.Halfen = false;
      obj.CloseEnds = true;
      obj.RemoveCorners_Rolling = false;
      obj.RemoveCorners_NonRolling = false;
      obj.RemoveCorners_Both = false;
      obj.Multicolor = false;
      obj.ChangeOrient = false;
      obj.AutoUpdate = false;
    end
    %%%  METHODS ; OUTPUT = NO   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    LoadRollingPath(obj, varargin)
    LoadHolePath(obj, varargin)
    Set_Wheel1BezRatio(obj, varargin)
    Set_RingParameters(obj, container)
    RemoveCorners( obj )
    SetColor( obj, ColorVector, varargin )
    SetupHole( obj, varargin )
    DEV_SetupHole_concave( obj, varargin )
    ProcessColors( obj )
    PlotGlisette( obj )
    PlotStarFilling( obj, ExtraOpts_pre )
    ProcessFleurette( obj )
    MakeVideo( obj, VidName, VideoOpts, varargin )
    %
    PlotPath( obj )
    %
    Resample( obj, varargin )
    %%%  METHODS ; OUTPUT = YES  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    obj_copy = MakeCopy( obj )
    VisualProfile( obj )
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  end
  methods (Static)
  end
end



