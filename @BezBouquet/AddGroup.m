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
  % remove given elements from previous groups
  Group_new = cell(1, size(obj.Group, 2));
  for i = 1:size( obj.Group, 2 )
    Group_new{i} = obj.Group{i}( ~ismember(obj.Group{i}, Gp_new) );
  end
  Group_new2  = cell(1, size(Group_new, 2));
  ctr = 1;
  for i = 1:size( Group_new, 2 )
    if ~isempty( Group_new{i} )
      Group_new2{ctr} = Group_new{i};
      ctr = ctr + 1;
    end
  end
  % move to the actual vector
  obj.Group = cell( 1, ctr+1 );
  for i = 1:ctr
    obj.Group{i} = Group_new2{i};
  end
  obj.Group{end} = Gp_new;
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