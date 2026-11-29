function MergeBouquet( obj, obj_other )

for i = 1:obj_other.nCurves
  obj.Curve{end+1} = obj_other.Curve{i}
end

obj.HasRefBez = [ obj.HasRefBez, obj_other.HasRefBez ]

obj.nCurves = obj.nCurves + obj_other.nCurves;

end