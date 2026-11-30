%%
Flower1 = BezFleurette( 'Hole' );
Flower1.LoadRollingPath( 'IndexedCurve', 'Circlegon', 2 )

Flower1.BPath.Flip();
Flower1.BPath.Shift( 2 );
%Flower1.PlotPath()

% load path from indexed example
Flower1.LoadHolePath( 'IndexedCurve', 'Circlegon', 2 )
Flower1.HPath.Rotate( -pi/4 );
Flower1.HPath.FitBox( [0.49, 0.49]' )
Flower1.HPath.Translate( [0,0.25]' )
Flower1.HPath.Rotate( -pi/2 );
Flower1.HPath.PlotHole()

%Flower1.DEV_SetupHole_concave( true )
Flower1.SetupHole( true )

% update all relevant parameter with each change of ratios
Flower1.AutoUpdate = true;

Flower1.Set_Wheel1BezRatio( 9, 8 );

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

Flower1.SetColor( {Cflower_y, Cflower_y},...
 'CumDist', 3 );

Flower1.ProcessFleurette()

Flower1.PlotFleurette()

%%

Flower2 = BezFleurette( 'Hole' );
Flower2.LoadRollingPath( 'IndexedCurve', 'Circlegon', 2 )

Flower2.BPath.Flip();
Flower2.BPath.Shift( 2 );

% load path from indexed example
Flower2.LoadHolePath( 'IndexedCurve', 'Circlegon', 2 )
Flower2.HPath.Rotate( -pi/4 );
Flower2.HPath.FitBox( [0.49, 0.49]' )
Flower2.HPath.Translate( [0,0.75]' )
Flower2.HPath.Rotate( -pi/2 );
Flower2.HPath.PlotHole()

%Flower2.DEV_SetupHole_concave( true )
Flower2.SetupHole( true )

% update all relevant parameter with each change of ratios
Flower2.AutoUpdate = true;

Flower2.Set_Wheel1BezRatio( 9, 8 );

Flower2.SetColor( {Cpurple_cl, Cpurple_cl},...
 'CumDist', 3 );

Flower2.ProcessFleurette()

Flower2.PlotFleurette()

%%

Boq = BezBouquet( Flower2 );
Boq.AddFleurette( Flower1, [] );
Boq.PlotBouquet();

Boq.MakeVideo( 'test' )
