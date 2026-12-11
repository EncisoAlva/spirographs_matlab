function UpdateColor( obj, IDX, ColorVector, varargin )

% in case of a wrong index, do nothing
if IDX < 0 || IDX > obj.nCurves
  return
end

% parse to a function, for manteinance
if IDX == 0
  % IDX=0 means change ALL curves
  for q = 1:obj.nCurves
    obj.Curve{q}.SetColor( ColorVector, varargin{:} );
  end
else
  obj.Curve{IDX}.SetColor( ColorVector, varargin{:} );
end

if IDX == 0 && obj.UsingTemplate
  obj.TmpFlr.SetColor( ColorVector, varargin{:} );
end

end