% The circular sliding wheel has a circular hole inside of it, and thus it
% is referred to as a ring. Inside the ring, there is a smaller circular
% wheel rolling; the marker is in this second wheel.

%%
% check available curves
BezPath.CheckExamples();

%%
% generate empty curve
Curve = BezFleurette( 'Ring2' );

% load path from example
%Curve.LoadRollingPath( 'UniqueCurve', 'LetterC' )

% load path from indexed example
Curve.LoadRollingPath( 'IndexedCurve', 'Circlegon', 2 )

% load path from SVG file
%Curve.LoadRollingPath( 'SVG', './curves_svg/Yscavenge.svg' )

%%
% pre-processing

Curve.RemoveCorners_Rolling = false;
Curve.RemoveCorners_NonRolling = true;

%Curve.BPath.Rotate( pi/2 );

Curve.BPath.Flip();

Curve.BPath.Shift( 2 );

if Curve.RemoveCorners_NonRolling
  Curve.BPath = Curve.OG_BPath;
  Curve.BPath.Flip();
  Curve.BPath = Curve.BPath.RemoveAllCorners( Curve.OG_BPath.CornerRoundingRadius );
  Curve.BPath.Flip();
  Curve.OG_BPath = Curve.BPath;
end

Curve.BPath.Flip();

Curve.PlotPath()

%%
% design parameters
%Curve.RemoveCorners_Rolling = true;
%Curve.RemoveCorners_NonRolling = false;

% update all relevant parameter with each change of ratios
Curve.AutoUpdate = true;
Curve.DebugFig = true;

%%
% designer parameters

% the parameters for the ring are more complex
% for compatibility with the terminology of Wild Gears, the sizes of the
% circles are given in terms of their perimeters as integers
WheelPerimeters = [];
WheelPerimeters.RollingCurve = 96;
WheelPerimeters.Wheel1_Outer = 80;
WheelPerimeters.Wheel1_Inner = 40;
WheelPerimeters.Wheel2       = 32;
WheelPerimeters.Wheel2MarkerRatio = 1;

Curve.Set_RingParameters( WheelPerimeters );

%%

% declaring common colors
Cmarigold  = [234, 162,  33]/255;
Cwhite     = [255, 255, 255]/255;
Cdkmagenta = [139,   0, 139]/255;
Cscarlet   = [255,  36,   0]/255;
Cblack     = [  0,   0,   0];
Cruby_cl   = [224,  17,  95]/255;
Cruby_dk   = [ 78,   9,  15]/255;
Cbatman_y  = [152, 136,  41]/255;
Cpurple    = [128,   0, 128]/255;
Cpurple_cl = [192,   0, 192]/255;
Cblue_fcy  = [ 36, 122, 253]/255;
Cflower_y  = [255, 229,  90]/255;
Cgreen_dk  = [  0,  71,   4]/255;
Cgreen_cl  = [  0, 255,   0]/255;
Ccyan      = [  0, 255, 255]/255;
Cpink      = [255, 192, 203]/255;
Cpink_neon = [255,  16, 240]/255;

% Curve.SetColor( {Cflower_y, Cblue_fcy},...
%  'CumDist', 1 );
Curve.SetColor( {Cmarigold, Cmarigold},...
 'CumDist');
Curve.ColorCycles = 13;
%'CumDist'
%'Bezier'

%%
% fast change

WheelPerimeters = [];
WheelPerimeters.RollingCurve = 144;
WheelPerimeters.Wheel1_Outer = 126;
WheelPerimeters.Wheel1_Inner =  56;
WheelPerimeters.Wheel2       =  24;
%WheelPerimeters.Wheel1CtrHoleDistRatio = .5;
WheelPerimeters.Wheel2MarkerRatio      = .75;

Curve.Set_RingParameters( WheelPerimeters );
Curve.Set_RingParameters( WheelPerimeters );

Curve.ProcessFleurette()

%Curve.ColorCycles = 5;

Curve.PlotFleurette()

%%
% video

Boq = BezBouquet( Curve );

Boq.PlotBouquet()

Boq.MakeVideo( 'test' )

%%

EO = [];
EO.KeepResult = true;

Curve.PlotStarFilling( EO );

%%

% WheelPerimeters = [];
% WheelPerimeters.RollingCurve =  6;
% WheelPerimeters.Wheel1_Outer =  4;
% WheelPerimeters.Wheel1_Inner =  2;
% WheelPerimeters.Wheel2       =  1;
% %WheelPerimeters.Wheel1CtrHoleDistRatio = .5;
% WheelPerimeters.Wheel2MarkerRatio      = 1;

% WheelPerimeters = [];
% WheelPerimeters.RollingCurve =  9;
% WheelPerimeters.Wheel1_Outer =  6;
% WheelPerimeters.Wheel1_Inner =  3;
% WheelPerimeters.Wheel2       =  1;
% %WheelPerimeters.Wheel1CtrHoleDistRatio = .5;
% WheelPerimeters.Wheel2MarkerRatio      = 1;

% WheelPerimeters = [];
% WheelPerimeters.RollingCurve =  9;
% WheelPerimeters.Wheel1_Outer =  6;
% WheelPerimeters.Wheel1_Inner =  4;
% WheelPerimeters.Wheel2       =  1;
% %WheelPerimeters.Wheel1CtrHoleDistRatio = .5;
% WheelPerimeters.Wheel2MarkerRatio      = 1;

% WheelPerimeters = [];
% WheelPerimeters.RollingCurve = 12;
% WheelPerimeters.Wheel1_Outer =  5;
% WheelPerimeters.Wheel1_Inner =  3;
% WheelPerimeters.Wheel2       =  1;
% %WheelPerimeters.Wheel1CtrHoleDistRatio = .5;
% WheelPerimeters.Wheel2MarkerRatio      = 1.5;

% WheelPerimeters = [];
% WheelPerimeters.RollingCurve = 12;
% WheelPerimeters.Wheel1_Outer = 10;
% WheelPerimeters.Wheel1_Inner =  4;
% WheelPerimeters.Wheel2       =  3;
% %WheelPerimeters.Wheel1CtrHoleDistRatio = .5;
% WheelPerimeters.Wheel2MarkerRatio      = .8;

% WheelPerimeters = [];
% WheelPerimeters.RollingCurve = 12;
% WheelPerimeters.Wheel1_Outer = 10;
% WheelPerimeters.Wheel1_Inner =  9;
% WheelPerimeters.Wheel2       =  6;
% %WheelPerimeters.Wheel1CtrHoleDistRatio = .5;
% WheelPerimeters.Wheel2MarkerRatio      = .8;

% WheelPerimeters = [];
% WheelPerimeters.RollingCurve = 12;
% WheelPerimeters.Wheel1_Outer = 11;
% WheelPerimeters.Wheel1_Inner =  8;
% WheelPerimeters.Wheel2       =  7;
% %WheelPerimeters.Wheel1CtrHoleDistRatio = .5;
% WheelPerimeters.Wheel2MarkerRatio      = .8;

% WheelPerimeters = [];
% WheelPerimeters.RollingCurve = 13;
% WheelPerimeters.Wheel1_Outer = 12;
% WheelPerimeters.Wheel1_Inner =  6;
% WheelPerimeters.Wheel2       =  5;
% %WheelPerimeters.Wheel1CtrHoleDistRatio = .5;
% WheelPerimeters.Wheel2MarkerRatio      = .8;

