function Pop( obj, varargin )

% if no index is provided, pop the last curve added
if isempty(varargin)
  IDX = obj.nCurves;
else
  IDX = varargin{1};
end

% if the index is out of range, do nothing
if IDX < 0 || IDX >obj.nCurves
  return
end

% for the curves, make a backup
tmpCurve = cell(1, obj.nCurves-1);
counter  = 1;
for i = 1:obj.nCurves
  if i ~= IDX
    tmpCurve{counter} = obj.Curve{i}.MakeCopy();
    counter = counter + 1;
  end
end
obj.Curve = tmpCurve;

% for the vectors, simple deletion
obj.UseBez(   IDX ) = [];
obj.UseWheel( IDX ) = [];

% update parameters
obj.nCurves = obj.nCurves - 1;

end