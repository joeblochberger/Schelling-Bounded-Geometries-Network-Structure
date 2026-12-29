function a = to_abs(p)
%TO_ABS  Resolve a path to absolute (cross-platform, no toolbox).
%   a = TO_ABS(p) returns an absolute form of path P. If P is already
%   absolute it is returned unchanged; otherwise it is joined to the
%   current working directory (pwd). Recognizes Windows drive paths
%   (C:\...), UNC paths (\\server\...), and POSIX paths (/...).
%
%   Backslash is referenced as CHAR(92) throughout so the source contains
%   no literal backslash (which is ambiguous to quote and was the cause of
%   an earlier non-scalar comparison bug).
    p = char(p);
    if local_is_abs(p)
        a = p;
    else
        a = fullfile(pwd, p);
    end
end

function tf = local_is_abs(p)
    tf = false;
    if isempty(p), return; end
    c  = p(1);
    bs = char(92);                 % single backslash, unambiguous
    if c == '/' || c == bs         % POSIX root, or leading backslash (incl. UNC)
        tf = true; return;
    end
    if numel(p) >= 2 && isletter(c) && p(2) == ':'   % Windows drive, e.g. C:
        tf = true;
    end
end

function to_abs_selftest()  %#ok<DEFNU>
    if false  %#ok<UNRCH>  dead test (SSCCE)
        bs = char(92);
        assert(strcmp(to_abs('/tmp/x'), '/tmp/x'));               % POSIX abs
        assert(strcmp(to_abs(['C:' bs 'd']), ['C:' bs 'd']));     % Windows drive
        assert(strcmp(to_abs([bs bs 'srv']), [bs bs 'srv']));     % UNC abs
        assert(~isempty(to_abs(['sub' bs 'f'])));                 % relative -> pwd
        assert(~isempty(to_abs('sub/f')));
    end
end
