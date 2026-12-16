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

% remove curve from groups
Group_new = cell(1, size(obj.Group,2) );
for i = 1:size(obj.Group,2)
  if ismember(IDX, obj.Group{i})
    Group_new_i = cell(1, size(obj.Group{i}, 2)-1);
  else
    Group_new_i = cell(1, size(obj.Group{i}, 2)  );
  end
  ctr = 1;
  for j = 1:size(obj.Group{i},2)
    if obj.Group{i}{j} ~= IDX
      if obj.Group{i}{j} < IDX
        Group_new_i{j} = obj.Group{i}{j};
      else
        Group_new_i{j} = obj.Group{i}{j}-1;
      end
      ctr = ctr+1;
    end
  end
  Group_new{i} = Group_new_i;
end
% remove empty groups
nNonemptyGps = 0;
for i = 1:size(Group_new,2)
  if ~isempty(Group_new{i})
    nNonemptyGps = nNonemptyGps + 1;
  end
end
if size(Group_new,2) ~= nNonemptyGps
  ctr = 1;
  Group_new2 = cell(1, nNonemptyGps);
  for i = 1:size(Group_new,2)
    if ~isempty( Group_new{i} )
      Group_new2{ctr} = Group_new{i};
    end
  end
  Group_new = Group_new2;
end
% resulting vector
obj.Group = Group_new;

% update parameters
obj.nCurves = obj.nCurves - 1;

end