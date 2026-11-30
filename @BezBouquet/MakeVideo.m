% Given a the list of curves created by a previous function, create a video
% file animating two circles rolling over the shape (one inside and one 
% outside) and simulating to paint its path.
%
% ---- INUPUT ------------------------------------------------------------
%   WheelRadius  Radius of spirograph wheel, a negative radius indicates
%                that the wheel rolls inside the curve [1]
%  MarkerRadius  Distance from the center of wheel to the marker; if it is
%                larger than the wheel radius, the marker is outside [1]
%   WhCtrPos1/2  Location of the wheel center at timestamps [2x?]
%  MarkerPos1/2  Location of marker at timepoints [2x?]
%MarkerAngle1/2  Angle of marker, at each timepoint, with respect to the
%                x-axis [1x?]
%     TotalTime  Duration of animation in seconds [1]
%     AfterTime  After animation is finished, the picture will stop for
%                this amount of seconds before ending the video [1]
%       VidName  Name of video file without extension [string]
%
% ---- OUTPUT ------------------------------------------------------------
% ** No explicit output. Video is saved to path. **
%
%
function MakeVideo( obj, varargin )

% video name
if ~isempty(varargin)
  VidName = varargin{1};
else
  VidName = 'animation';
end

% I want the videos to be ordered by date, by default
if obj.AddDateTimeIndex
  DateTimeNow = datetime('now');
  DateTimeNow.Format = 'yyMMdd-HH';
  DateTimeStr = string(DateTimeNow);
  %
  % search for a name that has not been used
  for RepeatIdx = 0:99
    CurrName = strcat(VidName,'-',DateTimeStr,'-',num2str(RepeatIdx,'%02d'));
    if ~isfile(strcat(CurrName,'.mp4')) && ~isfile(strcat(CurrName,'.avi'))
      VidName_use = CurrName;
      break
    end
  end
else
  VidName_use = VidName;
end

% determine duration of the video
if size(varargin,2) > 1
  obj.VideoTotalTime = varargin{2};
end
if size(varargin,2) > 2
  obj.VideoAfterTime = varargin{3};
end

% parameters
CenterRadii = zeros(1, obj.nCurves);
for i = 1:obj.nCurves
  CenterRadii(i) = obj.Curve{i}.Wheel1Radius;
end
nTimePts = ceil((obj.VideoTotalTime-obj.VideoAfterTime)*obj.VideoFPS);

%%
% PATCH
for i = 1:obj.nCurves
nPts = min( [...
  size(obj.Curve{i}.BezierPos,2), size(obj.Curve{i}.WhCtrPos,2), ...
  size(obj.Curve{i}.MarkerPos,2), size(obj.Curve{i}.MarkerAngle,2), ...
  size(obj.Curve{i}.LocTime,2), size(obj.Curve{i}.ColorFunc,2)...
  ]);
if size(obj.Curve{i}.BezierPos,2) > nPts
  obj.Curve{i}.BezierPos = obj.Curve{i}.BezierPos(:,1:nPts);
end
if size(obj.Curve{i}.WhCtrPos,2) > nPts
  obj.Curve{i}.WhCtrPos = obj.Curve{i}.WhCtrPos(:,1:nPts);
end
if size(obj.Curve{i}.MarkerPos,2) > nPts
  obj.Curve{i}.MarkerPos = obj.Curve{i}.MarkerPos(:,1:nPts);
end
if size(obj.Curve{i}.MarkerAngle,2) > nPts
  obj.Curve{i}.MarkerAngle = obj.Curve{i}.MarkerAngle(:,1:nPts);
end
if size(obj.Curve{i}.LocTime,2) > nPts
  obj.Curve{i}.LocTime = obj.Curve{i}.LocTime(1:nPts);
end
if size(obj.Curve{i}.ColorFunc,2) > nPts
  obj.Curve{i}.ColorFunc = obj.Curve{i}.ColorFunc(:,1:nPts);
end
end

%%

% for easy access
nPts = zeros(1,obj.nCurves);
for i = 1:obj.nCurves
  nPts(i) = min([size(obj.Curve{i}.BezierPos,2), size(obj.Curve{i}.WhCtrPos,2), ...
    size(obj.Curve{i}.MarkerPos,2), size(obj.Curve{i}.MarkerAngle,2), ...
    size(obj.Curve{i}.LocTime,2), size(obj.Curve{i}.ColorFunc,2)]);
end

% rolling wheel, as a polygon
aang = 0:(2*pi/ ceil( 2*pi/(obj.Tol/max(CenterRadii)) )):(2*pi);
aux_angles = unique(mod( 0:(pi/obj.nRollWheelAngles):(2*pi), 2*pi ));
circ1 = cell(1, obj.nCurves);
circ2 = cell(1, obj.nCurves);
for i = 1:obj.nCurves
switch obj.Curve{i}.Method
  case 'Default'
    circ1{i} = [cos(aang); sin(aang)];
  case 'Hole'
    circ1{i} = [ [cos(aang); sin(aang)], obj.Curve{i}.DecorativeHole ];
  case 'Ring2'
    DecorativeHole = (...
      [cos(aang); sin(aang)]*obj.Curve{i}.Wheel1Radius_Inner + ...
      [obj.Curve{i}.CtrHoleDist; 0]) / obj.Curve{i}.Wheel1Radius_Outer;
    circ1{i}  = [ [cos(aang); sin(aang)], DecorativeHole ];
    circ2{i} = [cos(aang); sin(aang)]*obj.Curve{i}.Wheel2Radius;
end
end

%%
% time is parametrized as a function of the cumulative distance traversed
% over the bezier curve, which is the only shared quantity
TimeFromCurve = cell(1,obj.nCurves);
TimeFromBez   = cell(1,obj.nCurves);
for i = 1:obj.nCurves
  TimeFromBez{i} = [0, cumsum( vecnorm( diff(obj.Curve{i}.BezierPos,1,2), 2, 1 ) )];
  TimeFromBez{i} = TimeFromBez{i} / TimeFromBez{i}(end);
  switch obj.TimeRefCurve
    case 'Bezier'
      TimeFromCurve{i} = TimeFromBez{i};
    case 'Wheel'
      TimeFromCurve{i} = [0, cumsum(vecnorm(diff(obj.Curve{i}.WhCtrPos, 1,2),2,1))];
      TimeFromCurve{i} = TimeFromCurve{i} / TimeFromCurve{i}(end);
    case 'Marker'
      TimeFromCurve{i} = [0, cumsum(vecnorm(diff(obj.Curve{i}.MarkerPos,1,2),2,1))];
      TimeFromCurve{i} = TimeFromCurve{i} / TimeFromCurve{i}(end);
    case 'Average'
    TimeFromCurve_pre = zeros(2,nPts(i));
    TimeFromCurve_pre(1,:) = [0, cumsum( vecnorm( diff(obj.Curve{i}.BezierPos,1,2), 2, 1 ) )];
    TimeFromCurve_pre(2,:) = [0, cumsum( vecnorm( diff(obj.Curve{i}.WhCtrPos, 1,2), 2, 1 ) )];
    TimeFromCurve_pre(1,:) = TimeFromCurve_pre(1,:) / TimeFromCurve_pre(1,end);
    TimeFromCurve_pre(2,:) = TimeFromCurve_pre(2,:) / TimeFromCurve_pre(2,end);
    TimeFromCurve{i} = mean(TimeFromCurve_pre,1);
  case 'Avg_MarkerBezier'
    TimeFromCurve_pre = zeros(2,nPts(i));
    TimeFromCurve_pre(1,:) = [0, cumsum( vecnorm( diff(obj.Curve{i}.MarkerPos,1,2), 2, 1 ) )];
    TimeFromCurve_pre(2,:) = [0, cumsum( vecnorm( diff(obj.Curve{i}.WhCtrPos, 1,2), 2, 1 ) )];
    TimeFromCurve_pre(1,:) = TimeFromCurve_pre(1,:) / TimeFromCurve_pre(1,end);
    TimeFromCurve_pre(2,:) = TimeFromCurve_pre(2,:) / TimeFromCurve_pre(2,end);
    TimeFromCurve{i} = mean(TimeFromCurve_pre,1);
  end
end

% adjust duration of video
for i = 1:obj.nCurves
  TimeFromCurve{i} = TimeFromCurve{i}*(obj.VideoTotalTime-obj.VideoAfterTime);
end

%%

% make sure that everything fits, and the creen ratio is ok
% if the curve is outside the path, prepare space beforehand
switch obj.VideoOrientation
  case 'in'
    ExtraBorder = 0;
  case 'out'
    ExtraBorder = 2*max(CenterRadii);
end
%
x0 =  Inf;
xF = -Inf;
y0 =  Inf;
yF = -Inf;
for i = 1:obj.nCurves
  x0 = min( [x0, min(obj.Curve{i}.DecorativeBez(1,:)), min(obj.Curve{i}.MarkerPos(1,:)) ]);
  xF = max( [xF, max(obj.Curve{i}.DecorativeBez(1,:)), max(obj.Curve{i}.MarkerPos(1,:)) ]);
  y0 = min( [y0, min(obj.Curve{i}.DecorativeBez(2,:)), min(obj.Curve{i}.MarkerPos(2,:)) ]);
  yF = max( [yF, max(obj.Curve{i}.DecorativeBez(2,:)), max(obj.Curve{i}.MarkerPos(2,:)) ]);
end
%
ExtraBorder = ExtraBorder + min( xF-x0, yF-y0 )*0.05/2; % some percent of extra margin
x0 = x0 -ExtraBorder;
xF = xF +ExtraBorder;
y0 = y0 -ExtraBorder;
yF = yF +ExtraBorder;
%
x_ran = xF - x0;
y_ran = yF - y0;
%
if y_ran/x_ran < obj.VideoRatio
  y_ran_new = x_ran*obj.VideoRatio;
  y0 = y0 - (y_ran_new - y_ran)/2;
  yF = yF + (y_ran_new - y_ran)/2;
else 
  if y_ran/x_ran > obj.VideoRatio
    x_ran_new = y_ran/obj.VideoRatio;
    x0 = x0 - (x_ran_new - x_ran)/2;
    xF = xF + (x_ran_new - x_ran)/2;
  end
end

% original figure
close all
set(0, 'DefaultFigureColor', obj.BackgroundColor);

f1 = figure('Visible','off','Name','Just the curve');
hold on
axis equal
axis off
%
xlim([x0 xF])
ylim([y0 yF])
if obj.VideoRatio == 16/9
  set(f1,'PaperPosition',[0 0 [1080 1920]*4],'PaperUnits','points');
end
%
f2 = figure('Visible','off','Name','With circle');

% video object
switch obj.VidoFormat
  case 'avi'
    v = VideoWriter(strcat(VidName_use,".avi"),'Motion JPEG AVI');
  otherwise
    v = VideoWriter(strcat(VidName_use,".mp4"),'MPEG-4');
end
v.Quality = 100;
open(v)

% main loop
idxx = cell(1,obj.nCurves);
for i = 1:obj.nCurves
  idxx{i} = 1:nPts(i);
end

WB = waitbar(0,strcat('Generating video (',VidName_use,'.mp4)...'), ...
  'Name','Spirograph over Bezier curves by Enciso-Alva (2025)');
for tt = 0:nTimePts
  % 
  % update progressbar
  waitbar(tt/nTimePts,WB);
  if getappdata(WB,'canceling')
    disp('Ended by user.')
    close(v);
    delete(WB)
    break
  end
  %
  clf(f2)
  copyobj(f1.Children,f2)
  set(0,"CurrentFigure",f2)
  %
  % base elements
  for i = 1:obj.nCurves
    if obj.UseBez(i)
      if obj.FillBezier
        fill(obj.Curve{i}.DecorativeBez(1,:),obj.Curve{i}.DecorativeBez(2,:), obj.Curve{i}.FillBezierColor, 'EdgeColor', 'none')
      else 
        plot(obj.Curve{i}.DecorativeBez(1,:),obj.Curve{i}.DecorativeBez(2,:),'Color',[.4 .4 .4],'LineWidth',2)
      end
    end
  end
  %
  % curves
  for i = 1:obj.nCurves
    CurrPts = idxx{i}(TimeFromCurve{i}<=tt/obj.VideoFPS);
    if isempty(CurrPts)
      continue
    end
    if obj.Curve{i}.Multicolor
      % add NaN so that Matlab understands that it is not a closed curve
      drawPts = [ obj.Curve{i}.MarkerPos(:,CurrPts), NaN(2,1)];
      drawCol = [ obj.Curve{i}.ColorFunc(:,CurrPts)'; NaN(1,3)];
      fill(drawPts(1,:),drawPts(2,:), 'k',...
        'FaceVertexCData',drawCol,'EdgeColor','interp','LineWidth',obj.LineWidth)
    else
      plot(obj.Curve{i}.MarkerPos(1,CurrPts),obj.Curve{i}.MarkerPos(2,CurrPts),...
        'Color',obj.Curve{i}.ColorVector{1},'LineWidth',obj.LineWidth)
    end
  end
  %
  % for the wheels, if needed
  for i = 1:obj.nCurves
    if obj.UseWheel(i)
      CurrPt = min( max(idxx{i}(TimeFromCurve{i}<=tt/obj.VideoFPS)), nPts(i));
      % locate center of wheels
      RefWheelCtr = obj.Curve{i}.WhCtrPos(:,CurrPt);
      RefAngle    = obj.Curve{i}.MarkerAngle(CurrPt);
      %
      % the white dot is unnecessarily challenging
      RefBez = obj.Curve{i}.BezierPos(:,CurrPt);
      %
      switch obj.Method
        case 'Default'
          fill(RefWheelCtr(1)+circ1{i}(1,:)*CenterRadii(i),RefWheelCtr(2)+circ1{i}(2,:)*CenterRadii(i), 'cyan', 'EdgeColor', 'none','FaceAlpha',0.15); 
        case 'Hole'
          th = RefAngle;
          rolled_circ = [cos(th), -sin(th); sin(th), cos(th)] * circ1{i} * CenterRadii(i);
          fill(RefWheelCtr(1)+rolled_circ(1,:),RefWheelCtr(2)+rolled_circ(2,:), 'cyan', 'EdgeColor', 'none','FaceAlpha',0.15); 
          %
          rolled_hole = [cos(th), -sin(th); sin(th), cos(th)] * obj.Curve{i}.DecorativeHole*CenterRadii(i);
          plot(RefWheelCtr(1)+rolled_hole(1,:), RefWheelCtr(2)+rolled_hole(2,:), 'Color',[0,0,0,0.5])
        case 'Ring2'
          th = RefAngle;
          rolled_circ = [cos(th), -sin(th); sin(th), cos(th)] * circ1{i} * CenterRadii(i);
          fill(RefWheelCtr(1)+rolled_circ(1,:),RefWheelCtr(2)+rolled_circ(2,:), 'cyan', 'EdgeColor', 'none','FaceAlpha',0.15);
      end
      %
      % these are drawn to emphasize that the rolling wheels are rolling
      for w = 1:size(aux_angles,2)
        plot(RefWheelCtr(1)+[0,cos(aux_angles(w)+RefAngle)*CenterRadii(i)],...
             RefWheelCtr(2)+[0,sin(aux_angles(w)+RefAngle)*CenterRadii(i)],...
             'Color',[0,0,0,0.5])
      end
      %
      % second wheel, specific to the Ring2 method
      switch obj.Method
        case 'Ring2'
          th2 = obj.Curve{i}.MarkerAngleW1Inn(CurrPt);
          rolled1_circ2 = [cos(th2), -sin(th2); sin(th2), cos(th2)]*(circ2{i} + ...
            [obj.Curve{i}.Wheel1Radius_Inner-obj.Curve{i}.Wheel2Radius; 0]);
          rolled2_circ2 = [cos(th), -sin(th); sin(th), cos(th)] * ( rolled1_circ2 + [obj.Curve{i}.CtrHoleDist; 0]); 
          fill(RefWheelCtr(1)+rolled2_circ2(1,:),RefWheelCtr(2)+rolled2_circ2(2,:), 'cyan', 'EdgeColor', 'none','FaceAlpha',0.15);
          %
          for w = 1:2:size(aux_angles,2)
            th3 = obj.Curve{i}.MarkerAngleW1Inn(CurrPt)/(obj.Curve{i}.Wheel2Radius/obj.Curve{i}.Wheel1Radius_Inner);
            aux_pts = [0,cos(aux_angles(w)-th3); 0,sin(aux_angles(w)-th3)] * obj.Curve{i}.Wheel2Radius;
            rolld1_aux_pts = [cos(th2), -sin(th2); sin(th2), cos(th2)] * (aux_pts + [obj.Curve{i}.Wheel1Radius_Inner-obj.Curve{i}.Wheel2Radius; 0]);
            rolld2_aux_pts = [cos(th), -sin(th); sin(th), cos(th)] * ( rolld1_aux_pts + [obj.Curve{i}.CtrHoleDist; 0]); 
            plot(RefWheelCtr(1)+rolld2_aux_pts(1,:), RefWheelCtr(2)+rolld2_aux_pts(2,:), 'Color',[0,0,0,0.5])
          end
      end
      % the white point
      scatter(RefBez(1),RefBez(2),10,'white','filled')
    end
  end
  %
  % marker points, for visibility
  for i = 1:obj.nCurves
    CurrPt = min( max(idxx{i}(TimeFromCurve{i}<=tt/obj.VideoFPS)), nPts(i));
    if obj.Curve{i}.Multicolor
      scatter(obj.Curve{i}.MarkerPos(1,CurrPt),obj.Curve{i}.MarkerPos(2,CurrPt),20,obj.Curve{i}.ColorFunc(:,CurrPt)','filled')
    else 
      scatter(obj.Curve{i}.MarkerPos(1,CurrPt),obj.Curve{i}.MarkerPos(2,CurrPt),20,obj.Curve{i}.ColorVector{1},'filled')
    end
  end
  %
  % extra white point for ring2 method
  for i = 1:obj.nCurves
    if obj.UseWheel(i)
      CurrPt = min( max(idxx{i}(TimeFromCurve{i}<=tt/obj.VideoFPS)), nPts(i));
      RefWheelCtr = obj.Curve{i}.WhCtrPos(:,CurrPt);
      RefAngle    = obj.Curve{i}.MarkerAngle(CurrPt);
      switch obj.Method
        case 'Ring2'
          th = RefAngle;
          RefPt2 = [cos(th), -sin(th); sin(th), cos(th)] *( ...
            [cos(obj.Curve{i}.MarkerAngleW1Inn(CurrPt)); sin(obj.Curve{i}.MarkerAngleW1Inn(CurrPt))] * obj.Curve{i}.Wheel1Radius_Inner ...
            + [obj.Curve{i}.CtrHoleDist; 0] ...
            ) + RefWheelCtr;
          scatter(RefPt2(1),RefPt2(2),10,'white','filled')
      end
    end
  end
  writeVideo(v,getframe)
end

%%
% stop for some time after everything is finished, WITH the wheel on
for stopper = 0:(obj.VideoFPS*(obj.VideoAfterTime/4))
  writeVideo(v,getframe)
end

% plot again, without the wheel
for dummyvar = 1:1
  clf(f2)
  copyobj(f1.Children,f2)
  set(0,"CurrentFigure",f2)
  %
  % base elements
  for i = 1:obj.nCurves
    if obj.UseBez(i)
      if obj.FillBezier
        fill(obj.Curve{i}.DecorativeBez(1,:),obj.Curve{i}.DecorativeBez(2,:), obj.Curve{i}.FillBezierColor, 'EdgeColor', 'none')
      else 
        plot(obj.Curve{i}.DecorativeBez(1,:),obj.Curve{i}.DecorativeBez(2,:),'Color',[.4 .4 .4],'LineWidth',2)
      end
    end
  end
  %
  % curves
  for i = 1:obj.nCurves
    CurrPts = idxx{i}(TimeFromCurve{i}<=tt/obj.VideoFPS);
    if isempty(CurrPts)
      continue
    end
    if obj.Curve{i}.Multicolor
      % add NaN so that Matlab understands that it is not a closed curve
      drawPts = [ obj.Curve{i}.MarkerPos(:,CurrPts), NaN(2,1)];
      drawCol = [ obj.Curve{i}.ColorFunc(:,CurrPts)'; NaN(1,3)];
      fill(drawPts(1,:),drawPts(2,:), 'k',...
        'FaceVertexCData',drawCol,'EdgeColor','interp','LineWidth',obj.LineWidth)
    else
      plot(obj.Curve{i}.MarkerPos(1,CurrPts),obj.Curve{i}.MarkerPos(2,CurrPts),...
        'Color',obj.Curve{i}.ColorVector{1},'LineWidth',obj.LineWidth)
    end
  end
  %
  % marker points, for visibility
  for i = 1:obj.nCurves
    CurrPt = min( max(idxx{i}(TimeFromCurve{i}<=tt/obj.VideoFPS)), nPts(i));
    if obj.Curve{i}.Multicolor
      scatter(obj.Curve{i}.MarkerPos(1,CurrPt),obj.Curve{i}.MarkerPos(2,CurrPt),20,obj.Curve{i}.ColorFunc(:,CurrPt)','filled')
    else 
      scatter(obj.Curve{i}.MarkerPos(1,CurrPt),obj.Curve{i}.MarkerPos(2,CurrPt),20,obj.Curve{i}.ColorVector{1},'filled')
    end
  end
  %
  writeVideo(v,getframe)
end

%%
% stop for some time after everything is finished
for stopper = 0:(obj.VideoFPS*(3*obj.VideoAfterTime/4))
  writeVideo(v,getframe)
end

% save as picture, it may be useful
[~,name_without_extension, ~] = fileparts(VidName_use);
saveas(f2, strcat(name_without_extension,'.png'));

% delete waitbar, if it is still around
if exist('WB','var')
  if getappdata(WB,'canceling')
    return
  end
  delete(WB)
end

% finalize the video object and close the figure
close(v);

end