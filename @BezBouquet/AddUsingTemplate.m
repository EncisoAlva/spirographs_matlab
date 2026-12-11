function AddUsingTemplate( obj )

% the point of templates is to use predefined parameters
ExtraOpts = [];
switch obj.TemplateName
  case 'MultipleHoles'
    ExtraOpts.MakeRefBez = false;
    ExtraOpts.PlotWheel  = true;
end

% this feels a bit unnecessary, it exist for ease of handle
obj.AddFleurette( obj.TmpFlr.MakeCopy(), ExtraOpts );

% if there is no reference curve yet, use the current one
if sum(obj.UseBez) == 0
  obj.UseBez(end) = true;
end

end