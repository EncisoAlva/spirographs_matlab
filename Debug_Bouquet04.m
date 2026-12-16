% declaring common colors
Cmarigold  = [234, 162,  33]/255;
Cwhite     = [255, 255, 255]/255;
Cdkmagenta = [139,   0, 139]/255;
Cscarlet   = [255,  36,   0]/255;
Cblack     = [  0,   0,   0];
Cruby_cl   = [224,  17,  95]/255;
Cruby_dk   = [ 78,   9,  15]/255;
Cbatman_y  = [152, 136,  41]/255;
Cpink_neon    = [128,   0, 128]/255;
Cpurple_cl = [192,   0, 192]/255;
Cblue_fcy  = [ 36, 122, 253]/255;
Cflower_y  = [255, 229,  90]/255;
Cgreen_dk  = [  0,  71,   4]/255;
Cgreen_cl  = [  0, 255,   0]/255;
Ccyan      = [  0, 255, 255]/255;
Cpink      = [255, 192, 203]/255;
Cpink_neon = [255,  16, 240]/255;

Boq = BezBouquet( );

%%

Flower1 = BezFleurette( 'Ring2' );
Flower1.LoadRollingPath( 'IndexedCurve', 'Circlegon', 2 )

Flower1.AutoUpdate = true;
Flower1.DebugFig = true;

Flower1.BPath.Flip();
Flower1.BPath.Shift( 2 );
%Flower1.PlotPath()

Flower1.BPath = Flower1.OG_BPath;
Flower1.BPath.Flip();
Flower1.BPath = Flower1.BPath.RemoveAllCorners( Flower1.OG_BPath.CornerRoundingRadius );
Flower1.BPath.Flip();
Flower1.OG_BPath = Flower1.BPath;
%Flower1.PlotPath()

Flower1.SetColor( {Cblue_fcy, Cblue_fcy}, 'CumDist', 9 );

WheelPerimeters = [];
WheelPerimeters.RollingCurve =  7;
WheelPerimeters.Wheel1_Outer =  6;
WheelPerimeters.Wheel1_Inner =  3;
WheelPerimeters.Wheel2       =  1;
WheelPerimeters.Wheel2MarkerRatio = 1;

Flower1.Set_RingParameters( WheelPerimeters );

Flower1.ProcessFleurette()

Flower1.PlotFleurette()

Flower_add = Flower1.MakeCopy();

Boq.AddFleurette( Flower_add, [] );

%%

Flower1.SetColor( {Cwhite, Cwhite}, 'CumDist', 9 );

WheelPerimeters = [];
WheelPerimeters.RollingCurve =  7;
WheelPerimeters.Wheel1_Outer =  6;
WheelPerimeters.Wheel1_Inner =  3;
WheelPerimeters.Wheel2       =  2;
WheelPerimeters.Wheel2MarkerRatio = 1;

Flower1.Set_RingParameters( WheelPerimeters );

Flower1.ProcessFleurette()

Flower1.PlotFleurette()

Flower_add = Flower1.MakeCopy();

Boq.AddFleurette( Flower_add, [] );

%%
Boq.UseBez(1) = 1;
Boq.UseWheel  = [true, true];

%%

Boq.UpdateColor( 2, {Cblue_fcy, Cblue_fcy, Cflower_y}, 'CumDist', 7 );

Boq.UpdateColor( 1, {Cwhite, Cflower_y}, 'CumDist', 7 );

%%
Boq.PlotBouquet();

%Boq.TimeRefCurve = 'Avg_Wheel1Bezier';

Boq.MakeVideo( 'test' )
