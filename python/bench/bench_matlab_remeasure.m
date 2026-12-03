function bench_matlab_remeasure(fixFile, outFile, reps, discLoad, maxAttempts)
% bench_matlab_remeasure  The 200-fixture bench with the load discipline of
% remeasure.py (committed for the 2026-11-27 Python run, the same one the
% 2026-12-02 re-measurement uses for all engines):
%
%   * MINIMUM of `reps` (default 5) VALID repetitions per fixture -- every
%     fixture, including the slow ones (the committed bench_matlab.m runs a
%     fixture whose first call took over slowCap seconds only ONCE);
%   * each REPETITION is discarded if the 1-min load average (first number of
%     /proc/loadavg, what `uptime` reports) exceeded `discLoad` (default 8)
%     at either end of it (checked before and after the timed call);
%   * the load at both ends of every kept repetition is recorded.
%
% Everything else is exactly bench_matlab.m: same fixtures, same build, same
% warm-up, MATLAB's own persistent memos left warm (as in the committed
% protocol; the memos emptied in Python/Rust are the Python/Rust-ONLY ones).
% One JSON line per fixture, in the remeasure.py format.
    if nargin < 3, reps = 5; end
    if nargin < 4, discLoad = 8.0; end
    if nargin < 5, maxAttempts = 12; end
    p = strsplit(path, pathsep); m = p(contains(p, [filesep 'toolbox' filesep 'maple']));
    if ~isempty(m), rmpath(m{:}); addpath(fullfile(matlabroot,'toolbox','symbolic','symbolic')); end
    addpath(fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'MATLAB'));   % CCA2/MATLAB
    F = jsondecode(fileread(fixFile));
    if isstruct(F), F = num2cell(F); end
    % warm the interpreter (JIT, class loading) on one cheap call that is not a fixture
    conjQ(QuaPol([1 0 1 0 0 0]));  biconjQ(QuaPol([1 0 1 0 0 0]));
    fid = fopen(outFile, 'w');
    for k = 1:numel(F)
        x = F{k};
        f = build(x);
        if strcmp(x.fn, 'conjQ'), call = @() conjQ(f); else, call = @() biconjQ(f); end
        times = zeros(1, 0);  loads = zeros(2, 0);  attempts = 0;  err = '';
        while numel(times) < reps && attempts < maxAttempts && isempty(err)
            attempts = attempts + 1;
            ls = load1();
            t0 = tic;
            try
                call();
                dt = toc(t0);
            catch e
                err = e.identifier;
                dt = NaN;
            end
            le = load1();
            if ~isempty(err)
                break
            end
            if max(ls, le) > discLoad
                continue                                  % load rose above the cap: discard this repetition
            end
            times(end+1) = dt;  loads(:,end+1) = [ls; le]; %#ok<AGROW>
        end
        if isempty(times)
            best = -1; worst = -1; sp = 'null'; sps = '-';
        else
            best = min(times); worst = max(times);
            sp = sprintf('%.6g', worst/best); sps = sp;
        end
        rw = strjoin(arrayfun(@(v) sprintf('%.17g', v), times, 'UniformOutput', false), ', ');
        lw = '';
        for c = 1:numel(times)
            if c > 1, lw = [lw, ', ']; end
            lw = [lw, sprintf('[%.4f, %.4f]', loads(1,c), loads(2,c))];
        end
        fprintf(fid, '{"id":%d,"fn":"%s","bucket":"%s","kind":"%s","src":"","err":"%s","n_valid":%d,"attempts":%d,"best":%.17g,"worst":%.17g,"spread":%s,"reps":[%s],"reps_load":[%s]}\n', ...
                x.id, x.fn, x.bucket, x.kind, err, numel(times), attempts, ...
                best, worst, sp, rw, lw);
        fprintf('%4d %-8s %-11s best %9.4f spread %-7s n=%d/%d %s\n', ...
                x.id, x.fn, x.kind, best, sps, numel(times), attempts, err);
    end
    fclose(fid);
end

function v = load1()
% the 1-min load average, the first number of /proc/loadavg (what `uptime` reports)
    fh = fopen('/proc/loadavg', 'r');
    line = fgets(fh);
    fclose(fh);
    parts = strsplit(line, ' ');
    v = str2double(parts{1});
end

function f = build(x)
    ff = mat(x.f);
    if isempty(x.V)
        f = QuaPol(ff);
        return
    end
    E = mat(x.E);  Fm = mat(x.F);
    if isempty(E), E = zeros(0,3); end
    if isempty(Fm), Fm = zeros(0,2); end
    f = QuaPol(mat(x.V), E, ff, Fm);
end

function M = mat(A)
% jsondecode gives a column for a single-row array of scalars written as [[...]]? No: [[a,b]]
% decodes to 1x2 and [[a,b],[c,d]] decodes to 2x2; a cell appears only for ragged input.
    if iscell(A), M = cell2mat(cellfun(@(r) r(:).', A, 'UniformOutput', false)); else, M = A; end
    if isvector(M) && size(M,1) > 1 && size(M,2) == 1, M = M.'; end
end
