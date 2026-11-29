function AddFleurette( obj, Curve, ExtraOpts )

obj.nCurves = obj.nCurves + 1;

obj.Curve{end+1} = Curve

if isfield( ExtraOpts, 'MakeRefBez' )
  if ExtraOpts.MakeRefBez
    obj.HasRefBez(end+1) = true;
  else
    obj.HasRefBez(end+1) = false;
  end
else
  obj.HasRefBez(end+1) = false;
end

end