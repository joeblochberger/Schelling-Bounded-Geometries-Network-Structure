function mp4_frame(v, f)
%MP4_FRAME  Capture figure f into MPEG-4 writer v, cropped to even dimensions
    fr = getframe(f);
    writeVideo(v, fr.cdata(1:2*floor(end/2), 1:2*floor(end/2), :));   % H.264 needs even dimensions
end
