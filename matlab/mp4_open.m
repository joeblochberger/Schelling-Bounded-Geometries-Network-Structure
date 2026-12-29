function v = mp4_open(path, nFrames, fps, minSeconds)
%MP4_OPEN  Open an MPEG-4 writer, frame rate lowered for short movies
%   v = MP4_OPEN(path, nFrames, fps, minSeconds)
%   frame rate  min(fps, nFrames/minSeconds), at least 1
%   frames      written with MP4_FRAME
    v = VideoWriter(path, 'MPEG-4');
    v.FrameRate = max(1, min(fps, nFrames / minSeconds));
    v.Quality = 90;
    open(v);
end
