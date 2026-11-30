function PlotBouquet( obj )

% process colors, due to updates
for i = 1:obj.nCurves
  obj.Curve{i}.ProcessColors()
end

% new figure
figure();
hold on
axis equal
if obj.DebugFig
  axis on
  grid on
else
  set(gca, 'XColor', 'none', 'YColor', 'none');
  grid off
end
set(gca,'Color','k')

for i = 1:obj.nCurves
  if obj.UseBez(i)
    % fill the bezier curve, for reference
    if obj.DebugFig
      fill(obj.Curve{i}.DecorativeBez(1,:),obj.Curve{i}.DecorativeBez(2,:), ...
        .15*[1,1,1], 'EdgeColor', 'none')
    else
      plot(obj.Curve{i}.DecorativeBez(1,:),obj.Curve{i}.DecorativeBez(2,:), 'Color', ...
        .15*[1,1,1], 'LineWidth',3)
    end
  end
end

% actual plot
for i = 1:obj.nCurves
  if obj.Curve{i}.Multicolor
    drawPts = [ obj.Curve{i}.MarkerPos, NaN(2,1)];
    drawCol = [ obj.Curve{i}.ColorFunc'; NaN(1,3)];
    fill(drawPts(1,:),drawPts(2,:),...
      [0,0,0],'FaceVertexCData',drawCol,'EdgeColor','interp','LineWidth',2)
  else
   plot(obj.Curve{i}.MarkerPos(1,:),obj.Curve{i}.MarkerPos(2,:),...
      'Color',obj.Curve{i}.ColorVector{1}, 'LineWidth',2)
  end
end

% reference points for multicolor
if obj.DebugFig
for i = 1:obj.nCurves
if obj.Curve{i}.Multicolor
  switch obj.Curve{i}.ColorRefCurve
    case 'CumDist'
      ColorVal = cumsum([0, vecnorm( diff( obj.Curve{i}.MarkerPos, 1,2), 2,1 )]);
    case 'Bezier'
      ColorVal = cumsum([0, vecnorm( diff( obj.Curve{i}.BezierPos, 1,2), 2,1 )]);
  end
  ColorVal = ColorVal/ColorVal(end);
  for rref = 0:(0.5/obj.Curve{i}.ColorCycles):1
    [~,iidx] = max(ColorVal(ColorVal<=rref));
    scatter(obj.Curve{i}.MarkerPos(1,iidx),obj.Curve{i}.MarkerPos(2,iidx),'red','filled','o')
  end
end
end
end

end