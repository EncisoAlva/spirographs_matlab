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

Boq = BezBouquet( );

%%
for scale = [4, 3, 2, 1]/4

Flower1 = BezFleurette( 'Hole' );
Flower1.LoadRollingPath( 'IndexedCurve', 'Circlegon', 2 )

Flower1.BPath.Flip();
Flower1.BPath.Shift( 2 );
%Flower1.PlotPath()

Flower1.BPath = Flower1.OG_BPath;
Flower1.BPath.Flip();
Flower1.BPath = Flower1.BPath.RemoveAllCorners( Flower1.OG_BPath.CornerRoundingRadius );
Flower1.BPath.Flip();
Flower1.OG_BPath = Flower1.BPath;
%Flower1.PlotPath()

% load path from indexed example
Flower1.LoadHolePath( 'IndexedCurve', 'Polygon', 4 )
Flower1.HPath.Rotate( -pi/4 );
Flower1.HPath.FitBox( scale*[0.99, 0.99]' )
Flower1.HPath.Translate( [0,.99-0.5*scale]' )
Flower1.HPath.Rotate( -pi/2 );
Flower1.HPath.PlotHole()

%Flower1.DEV_SetupHole_concave( true )
Flower1.SetupHole( true )

% update all relevant parameter with each change of ratios
Flower1.AutoUpdate = true;

Flower1.Set_Wheel1BezRatio( 4, 3 );

Flower1.SetColor( {Ccyan, Ccyan},...
 'CumDist', 3 );

Flower1.ProcessFleurette()

Flower1.PlotFleurette()

Flower_add = Flower1.MakeCopy();

Boq.AddFleurette( Flower_add, [] );

end

%%

Curve = BezFleurette( 'Default' );
Curve.LoadRollingPath( 'IndexedCurve', 'Circlegon', 2 )

Curve.BPath.Flip();
Curve.BPath.Shift( 2 );
Curve.PlotPath()

Curve.AutoUpdate = true;
Curve.SetColor( {Ccyan, Ccyan},...
 'CumDist', 2 );

Curve.Wheel1MarkerRatio = 1;

Curve.Set_Wheel1BezRatio( 4, 3 );

Curve.ProcessFleurette()

Curve.PlotFleurette()

Boq.AddFleurette(Curve, [])

%%
Boq.UseBez(1) = 1;

%%
Boq.PlotBouquet();

%Boq.TimeRefCurve = 'Avg_Wheel1Bezier';

Boq.MakeVideo( 'test' )
