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

%%

ShowMidsteps = true;

%%

Boq = BezBouquet( 'MultipleHoles' );

Boq.TmpFlr.LoadRollingPath( 'IndexedCurve', 'Circlegon', 2 )

Boq.TmpFlr.BPath.Flip();
Boq.TmpFlr.BPath.Shift( 2 );
%Boq.TmpFlr.PlotPath()

Boq.TmpFlr.BPath = Boq.TmpFlr.OG_BPath;
Boq.TmpFlr.BPath.Flip();
Boq.TmpFlr.BPath = Boq.TmpFlr.BPath.RemoveAllCorners( Boq.TmpFlr.OG_BPath.CornerRoundingRadius );
Boq.TmpFlr.BPath.Flip();
Boq.TmpFlr.OG_BPath = Boq.TmpFlr.BPath;
%Boq.TmpFlr.PlotPath()

% update all relevant parameter with each change of ratios
Boq.TmpFlr.AutoUpdate = true;

Boq.TmpFlr.SetColor( {Ccyan, Ccyan},...
 'CumDist', 3 );

%%
for scale = [4, 3, 2, 1]/4

% load path from indexed example
Boq.TmpFlr.LoadHolePath( 'IndexedCurve', 'Polygon', 4 )
Boq.TmpFlr.HPath.Rotate( -pi/4 );
Boq.TmpFlr.HPath.FitBox( scale*[0.99, 0.99]' )
Boq.TmpFlr.HPath.Translate( [0,.99-0.5*scale]' )
Boq.TmpFlr.HPath.Rotate( -pi/2 );
if ShowMidsteps
  Boq.TmpFlr.HPath.PlotHole()
end

%Boq.TmpFlr.DEV_SetupHole_concave( ShowMidsteps )
Boq.TmpFlr.SetupHole( ShowMidsteps )

Boq.TmpFlr.Set_Wheel1BezRatio( 4, 3 );

Boq.TmpFlr.ProcessFleurette()

if ShowMidsteps
  Boq.TmpFlr.PlotFleurette()
end

Boq.AddUsingTemplate()

end

%%

Boq.UpdateColor( 0, {Ccyan, Ccyan},...
 'CumDist', 3 );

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
