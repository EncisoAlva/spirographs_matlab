function MergeBouquet( obj, obj_other )

% add all other curves
for i = 1:obj_other.nCurves
  obj.Curve{end+1} = obj_other.Curve{i};
end

% update parameters
obj.UseBez   = [ obj.UseBez,   obj_other.UseBez   ];
obj.UseWheel = [ obj.UseWheel, obj_other.UseWheel ];
obj.Tol      = min( obj.Tol, obj_other.Tol );
obj.nCurves  = obj.nCurves + obj_other.nCurves;

end