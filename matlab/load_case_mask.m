function mask = load_case_mask(case_name, N)
%LOAD_CASE_MASK  Load a named immovable-cell mask from the data file.
%   mask = LOAD_CASE_MASK(case_name, N) returns an NxN logical mask for
%   the named boundary case. 'donut' returns an all-false mask (free
%   torus). 'baltimore','shapes','cells' load the corresponding variable
%   from CommonFeatures_50x50_Grid.mat (must be on the MATLAB path).
    case_name = lower(char(case_name));
    if strcmp(case_name, 'donut')
        mask = false(N, N);
        return
    end
    fname = 'CommonFeatures_50x50_Grid.mat';
    % Resolve only the data file bundled beside this src/ directory.
    here = fileparts(mfilename('fullpath'));
    fpath = fullfile(here, '..', 'data', fname);
    if exist(fpath, 'file') ~= 2
        fpath = '';
    end
    if isempty(fpath)
        error('load_case_mask:fileMissing', ...
            ['%s not found in the bundled data/ directory. Restore the ' ...
             'release data file or pass an explicit mask to schelling_master.'], fname);
    end
    S = load(fpath);
    switch case_name
        case 'baltimore', key = 'BmoreCity1941';
        case 'shapes',    key = 'RandomShapes';
        case 'cells',     key = 'PeriodicCells';
        otherwise
            error('load_case_mask:badCase', ...
                'Unknown case ''%s''. Valid: donut, baltimore, shapes, cells.', ...
                case_name);
    end
    if ~isfield(S, key)
        error('load_case_mask:keyMissing', '%s not found in %s.', key, fname);
    end
    mask = logical(S.(key));
    if ~isequal(size(mask), [N, N])
        error('load_case_mask:sizeMismatch', ...
            'Mask %s is %dx%d but N=%d.', key, size(mask,1), size(mask,2), N);
    end
end

function load_case_mask_selftest()  %#ok<DEFNU>
    if false  %#ok<UNRCH>  dead test (SSCCE)
    m = load_case_mask('donut', 50);
    assert(isequal(size(m), [50 50]) && ~any(m(:)));
    end
end
