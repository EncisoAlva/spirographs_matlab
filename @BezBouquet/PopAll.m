function PopAll( obj )

% remove all curves but keep any other configuration, if any
obj.nCurves  = 0;
obj.Curve    = { };
obj.UseBez   = [];
obj.UseWheel = [];
obj.Group = {};

end