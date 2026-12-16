function AddGroup( obj, Gp_new, varargin )

% if there are no groups, check nothing
if isempty( obj.Group )
  obj.Group{end+1} = Gp_new;
  return
end

% check if given groups are to be changed
if ~isempty( varargin )
  Replace = varargin{1};
else
  Replace = false;
end

% check 
if Replace
  %
else
  % check curves already on a group
  UsedCurve = false(1, obj.nCurves);
  for i = 1:size( obj.Group, 2 )
    for j = 1:size( obj.Group{i}, 2 )
      UsedCurve( obj.Group{i}{j} ) = true;
    end
  end
  % add only curves that are not already on a group
  Gp_new_unused = Gp_new( ~ismember(Gp_new, UsedCurve) );
  if ~isempty( Gp_new_unused )
    obj.Group{end+1} = Gp_new;
  end
end

end