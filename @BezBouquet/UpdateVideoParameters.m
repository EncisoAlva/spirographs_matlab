function UpdateVideoParameters( obj, VideoOpts, varargin )

if isfield(VideoOpts, 'AddDateTimeIndex')
  obj.AddDateTimeIndex = VideoOpts.AddDateTimeIndex;
end

if isfield(VideoOpts, 'VideoTotalTime')
  obj.VideoTotalTime = VideoOpts.VideoTotalTime;
end
if isfield(VideoOpts, 'VideoAfterTime')
  obj.VideoAfterTime = VideoOpts.VideoAfterTime;
end
if isfield(VideoOpts, 'VideoBeforeTime')
  obj.VideoBeforeTime = VideoOpts.VideoBeforeTime;
end

if isfield(VideoOpts, 'LineWidth')
  obj.LineWidth = VideoOpts.LineWidth;
end

if isfield(VideoOpts,'VideoFormat') 
  obj.VideoFormat = VideoOpts.VideoFormat;
end

if isfield(VideoOpts,'VideoOrientation')
  obj.VideoOrientation = VideoOpts.VideoOrientation;
end
if isfield(VideoOpts, 'BackgroundColor')
  obj.BackgroundColor = VideoOpts.BackgroundColor;
end
if isfield(VideoOpts, 'FillBezier')
  obj.FillBezier = VideoOpts.FillBezier;
end
if isfield(VideoOpts, 'FillBezierColor')
  obj.FillBezierColor = VideoOpts.FillBezierColor;
end
if isfield(VideoOpts, 'FillMarkerCurve')
  obj.FillMarkerCurve = VideoOpts.FillMarkerCurve;
end

if isfield(VideoOpts,'VideoRatio')
  obj.VideoRatio = VideoOpts.VideoRatio;
end

end