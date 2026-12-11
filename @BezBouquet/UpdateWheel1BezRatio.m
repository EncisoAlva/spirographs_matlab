function UpdateWheel1BezRatio( obj, A, B )

% reject troublesome parameters
if B == 0
  return
end

for i = 1:obj.nCurves
  obj.Curve{i}.Set_Wheel1BezRatio( A, B );
  obj.Curve{i}.ProcessFleurette();
end

if obj.UsingTemplate
  obj.TmpFlr.Set_Wheel1BezRatio( A, B );
  obj.TmpFlr.ProcessFleurette();
end

end