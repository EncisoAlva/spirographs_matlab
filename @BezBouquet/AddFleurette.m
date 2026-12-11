function AddFleurette( obj, Curve, ExtraOpts )

% index to which the curve will be added
if isfield( ExtraOpts, 'Replace' ) && ExtraOpts.Replace
  if ExtraOpts.Replace > obj.nCurves || ExtraOpts.Replace <= 0
    idx = obj.nCurves + 1;
  else
    idx = ExtraOpts.Replace;
  end
else
  idx = obj.nCurves + 1;
end

% use Bezier curve as reference?
if isfield( ExtraOpts, 'MakeRefBez' )
  obj.UseBez(idx) = ExtraOpts.MakeRefBez;
else
  obj.UseBez(idx) = false;
end

% plot rolling wheels?
if isfield( ExtraOpts, 'PlotWheel' )
  obj.UseWheel(idx) = ExtraOpts.PlotWheel;
else
  obj.UseWheel(idx) = true;
end

% updating parameters
if idx == obj.nCurves + 1
  % if there is a replacement, don't increase
  obj.nCurves = obj.nCurves + 1;
end
obj.Curve{idx} = Curve;
obj.Tol = min( obj.Tol, Curve.Tol );

end