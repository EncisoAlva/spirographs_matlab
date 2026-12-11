function AddUsingTemplate( obj )

% the point of templates is to use predefined parameters
ExtraOpts = [];
switch obj.obj.TemplateName
  case 'MultipleHoles'
    ExtraOpts.MakeRefBez = false;
    ExtraOpts.PlotWheel  = true;
end

% this feels a bit unnecessary, it exist for ease of handle
obj.AddFleurette( Boq.TmpFlr.MakeCopy(), ExtraOpts );

end