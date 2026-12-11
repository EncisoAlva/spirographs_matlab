function UpdateColor( obj, IDX, ColorVector, varargin )

% in case of a wrong index, do nothing
if IDX < 0 || IDX > obj.nCurves
  return
end

% parse to a function, for manteinance
obj.Curve{IDX}.SetColor( ColorVector, varargin );

end