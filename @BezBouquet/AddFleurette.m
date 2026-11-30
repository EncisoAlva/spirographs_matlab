function AddFleurette( obj, Curve, ExtraOpts )

% updating parameters
obj.nCurves = obj.nCurves + 1;
obj.Curve{end+1} = Curve;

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

end