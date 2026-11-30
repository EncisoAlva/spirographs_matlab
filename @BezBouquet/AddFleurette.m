function AddFleurette( obj, Curve, ExtraOpts )

% use Bezier curve as reference?
if isfield( ExtraOpts, 'MakeRefBez' )
  obj.UseBez(end+1) = ExtraOpts.MakeRefBez;
else
  obj.UseBez(end+1) = false;
end

% plot rolling wheels?
if isfield( ExtraOpts, 'PlotWheel' )
  obj.UseWheel = ExtraOpts.PlotWheel;
else
  obj.UseWheel(end+1) = true;
end

% updating parameters
obj.nCurves = obj.nCurves + 1;
obj.Curve{end+1} = Curve;
obj.Tol = min( obj.Tol, Curve.Tol );

end