% =========================================================================
%  IC_removal_summary.m
%  One table of all subjects: which ICs were removed automatically
%  (adjusted-ADJUST eye ICs, ICLabel Eye/Muscle >= 0.8) and which by hand
%  (implant ICs, CI only), with the reason, epochs and seconds left.
%
%  Run it AFTER the manual decisions were applied (script4 -> y), so that the
%  CI files ..._ADJeye_ICL_MAN.set exist.
%    NH : <id>_eeg_open/close_ucbip_hlpfilt0145_ADJeye_ICL.set
%    CI : <id>_eeg_open/close_CI_ucbip_hlpfilt0145_ADJeye_ICL_MAN.set
%
%  It also checks that each CI _MAN file removed the same automatic ICs as
%  the _ADJeye_ICL file that was reviewed, and lists the files to redo.
%
%  Output (in MatlabCodes): IC_removal_summary_ADJeye_ICL.xlsx
%    sheet "per_file"  : one row per recording
%    sheet "by_group"  : mean / SD / range per group x condition
%    sheet "check"     : rows where the decision file differs from the
%                        decisions agreed during the review (typo check)
% =========================================================================

clear; clc;

%% ── SETTINGS ────────────────────────────────────────────────────────────
CODE_DIR = fileparts(mfilename('fullpath'));
BASE_DIR = fileparts(CODE_DIR);
if ~isfolder(fullfile(BASE_DIR, 'eeg_open_eye'))
    CODE_DIR = 'C:\Users\A\Dropbox\OlaEEG\eeganalysis\MatlabCodes';
    BASE_DIR = fileparts(CODE_DIR);
end

DATASETS = {
%   folder           name part        group  cond  file tag
    'eeg_open_eye',  '_eeg_open',     'NH',  'EO', '_ucbip_hlpfilt0145_ADJeye_ICL';
    'eeg_open_CI',   '_eeg_open_CI',  'CI',  'EO', '_ucbip_hlpfilt0145_ADJeye_ICL_MAN';
    'eeg_close_eye', '_eeg_close',    'NH',  'EC', '_ucbip_hlpfilt0145_ADJeye_ICL';
    'eeg_close_CI',  '_eeg_close_CI', 'CI',  'EC', '_ucbip_hlpfilt0145_ADJeye_ICL_MAN';
};
SUBJECTS.NH = [2 3 4 6 7 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 28 29 30 31 32];
SUBJECTS.CI = 1:25;

DEC_FILE = fullfile(CODE_DIR, 'manual_IC_decisions_ADJeye_ICL.csv');
OUT_FILE = fullfile(CODE_DIR, 'IC_removal_summary_ADJeye_ICL.xlsx');

MIN_SECONDS = 60;    % exclusion rule
MAX_ICS     = 10;    % exclusion rule: more than this many ICs removed

% Known problems (from the report and the manual review)
NOTES = {
    'eeg_close_CI', 6,  'low-pass ~30 Hz in the recording: exclude from FOOOF 1-40 Hz';
    'eeg_close_CI', 16, 'same file as eeg_open_CI 16 (duplicate): check TRC';
    'eeg_open_CI',  16, 'same file as eeg_close_CI 16 (duplicate): check TRC';
    'eeg_close_CI', 22, 'less than 60 s clean data';
    'eeg_open_CI',  5,  'little data (80 s): sensitivity analysis';
    'eeg_open_CI',  20, '9 ICs removed (IC 9 kept, conservative)';
    'eeg_open_CI',  9,  'manual ICs 16 17: re-check that both are at the T7/T8 edge';
};
% narrow beta/gamma peak in many ICs (probably the processor): check in FOOOF
PEAK_SUBJ = [2 5 8 10 13 17 19];

% Manual decisions agreed during the review ([] = none). Used only to check
% the decision file for typos; the file itself is what script 3 applied.
AGREED.eeg_close_CI = {1,[22 24]; 2,15; 3,[14 15]; 4,23; 5,[]; 6,25; 7,[21 24];
    8,24; 9,[19 23]; 10,24; 11,[23 25]; 12,[4 24]; 13,[21 22 23]; 14,[23 24]; 15,11;
    16,25; 17,20; 18,[13 24]; 19,18; 20,[]; 21,[16 22]; 22,[16 23]; 23,[];
    24,[]; 25,[24 25]};
AGREED.eeg_open_CI = {2,[13 19]; 3,[7 14]; 4,23; 5,[]; 6,[19 25]; 7,24; 8,[];
    9,[16 17]; 11,[]; 12,[10 21]; 13,[12 17]; 14,[]; 15,[18 21]; 16,25; 17,[];
    18,[5 24]; 19,[]; 20,23; 21,[11 15 19]; 22,20; 23,23; 24,[]; 25,[]};

%% ── EEGLAB ──────────────────────────────────────────────────────────────
if ~exist('pop_loadset', 'file')
    error('EEGLAB is not on the path. Run: addpath(''<eeglab folder>''); eeglab nogui');
end

%% ── MANUAL DECISIONS (reason text) ──────────────────────────────────────
dec = cell(0, 4);   % folder, subject, ICs, reason
if isfile(DEC_FILE)
    T = readtable(DEC_FILE, 'Delimiter', ',', 'TextType', 'char', 'Format', '%s%f%s%s%s%s');
    for k = 1:height(T)
        dec(end+1, :) = {T.folder{k}, T.subject(k), str2num(char(T.ICs_manual{k})), T.reason{k}}; %#ok<AGROW,ST2NM>
    end
    fprintf('Decision file: %d rows (%s)\n', size(dec,1), DEC_FILE);
else
    warning('Decision file not found: %s', DEC_FILE);
end

%% ── LOOP OVER FILES ─────────────────────────────────────────────────────
head = {'group','condition','subject','folder','file','n_ICs', ...
        'ICs_auto_ADJUST_eye','ICs_auto_ICLabel','n_auto', ...
        'ICs_manual','n_manual','manual_reason', ...
        'ICs_removed_all','n_removed','pct_ICs_removed', ...
        'epochs','seconds','exclude','flags'};
rows = cell(0, numel(head));
chk  = cell(0, 5);
redo = {};          % _MAN files whose automatic ICs differ from the reviewed file

for d = 1:size(DATASETS, 1)
    [folder, part, group, cond, tag] = DATASETS{d, :};
    for s = SUBJECTS.(group)
        id    = num2str(s);
        fname = [id part tag '.set'];
        fpath = fullfile(BASE_DIR, folder, id);
        flags = {};
        if ~isfile(fullfile(fpath, fname))
            if strcmp(group, 'CI') && ~(strcmp(cond, 'EO') && ismember(s, [1 10]))
                flags{end+1} = 'FILE MISSING'; %#ok<SAGROW>
                rows(end+1, :) = {group, cond, s, folder, fname, NaN, '', '', NaN, '', NaN, '', ...
                                  '', NaN, NaN, NaN, NaN, 'yes', strjoin(flags, '; ')}; %#ok<SAGROW>
            end
            continue
        end
        [~, EEG] = evalc('pop_loadset(''filename'', fname, ''filepath'', fpath, ''loadmode'', ''info'')');   % quiet: hides the harmless .fdt messages
        M = EEG.etc.MADE;
        adj = get_field(M, 'badICs_ADJUST');
        icl = get_field(M, 'badICs_ICLabel');
        man = get_field(M, 'badICs_manual');
        all_ic = get_field(M, 'badICs');
        % number of ICs from the saved ICA weights (the ICA in the cleaned file can be emptied)
        ica_mat = fullfile(fpath, [id part '_MADE_ICA.mat']);
        if isfile(ica_mat)
            W = load(ica_mat, 'icaweights');  n_ic = size(W.icaweights, 1);  clear W
        else
            n_ic = size(EEG.icaweights, 1) + numel(all_ic);
            flags{end+1} = 'ICA .mat not found, n_ICs estimated'; %#ok<SAGROW>
        end
        n_auto = numel(unique([adj icl]));
        sec = EEG.trials * EEG.pnts / EEG.srate;

        reason = '';
        if strcmp(group, 'CI')
            k = find(strcmp(dec(:,1), folder) & cellfun(@(x) isequal(x, s), dec(:,2)), 1, 'last');
            if isempty(k)
                flags{end+1} = 'not in decision file'; %#ok<SAGROW>
            else
                reason = dec{k, 4};
                if ~isequal(sort(dec{k,3}(:)'), sort(man(:)'))
                    flags{end+1} = 'decision file differs from .set (apply again)'; %#ok<SAGROW>
                end
            end
            % compare with the decisions agreed during the review
            A = AGREED.(folder);
            ka = find(cell2mat(A(:,1)) == s, 1);
            if ~isempty(ka) && ~isequal(sort(A{ka,2}(:)'), sort(man(:)'))
                chk(end+1, :) = {folder, s, num2str(man), num2str(A{ka,2}), reason}; %#ok<AGROW>
                flags{end+1} = sprintf('manual differs from review (%s)', num2str(A{ka,2})); %#ok<SAGROW>
            end
            % automatic ICs must be the same as in the reviewed _ADJeye_ICL file
            rev_name = [id part strrep(tag, '_MAN', '') '.set'];
            if isfile(fullfile(fpath, rev_name))
                [~, R] = evalc('pop_loadset(''filename'', rev_name, ''filepath'', fpath, ''loadmode'', ''info'')');
                if ~isequal(get_field(R.etc.MADE, 'badICs_ADJUST'), adj) || ...
                   ~isequal(get_field(R.etc.MADE, 'badICs_ICLabel'), icl)
                    flags{end+1} = sprintf('AUTO ICs DIFFER from reviewed file (%s): delete _MAN and run again', ...
                        num2str(unique([get_field(R.etc.MADE, 'badICs_ADJUST') get_field(R.etc.MADE, 'badICs_ICLabel')]))); %#ok<SAGROW>
                    redo{end+1} = fullfile(fpath, fname); %#ok<SAGROW>
                end
            end
            if ismember(s, PEAK_SUBJ), flags{end+1} = 'narrow beta/gamma peak: check FOOOF'; end %#ok<SAGROW>
        end

        kn = find(strcmp(NOTES(:,1), folder) & cell2mat(NOTES(:,2)) == s);
        for q = kn(:)', flags{end+1} = NOTES{q,3}; end %#ok<SAGROW>

        excl = {};
        if sec < MIN_SECONDS, excl{end+1} = sprintf('<%d s', MIN_SECONDS); end %#ok<SAGROW>
        if numel(all_ic) > MAX_ICS, excl{end+1} = sprintf('>%d ICs', MAX_ICS); end %#ok<SAGROW>
        if strcmp(folder, 'eeg_close_CI') && s == 6, excl{end+1} = 'low-pass 30 Hz'; end %#ok<SAGROW>
        if isempty(excl), excl_txt = 'no'; else, excl_txt = ['yes: ' strjoin(excl, ', ')]; end

        rows(end+1, :) = {group, cond, s, folder, fname, n_ic, ...
            num2str(adj), num2str(icl), n_auto, ...
            num2str(man), numel(man), reason, ...
            num2str(all_ic), numel(all_ic), round(100*numel(all_ic)/n_ic, 1), ...
            EEG.trials, sec, excl_txt, strjoin(flags, '; ')}; %#ok<AGROW>
        fprintf('%s %s %2d | auto %-18s | manual %-9s | %2d/%2d ICs | %3d ep\n', ...
            group, cond, s, num2str(unique([adj icl])), num2str(man), numel(all_ic), n_ic, EEG.trials);
    end
end

%% ── SUMMARY PER GROUP x CONDITION ───────────────────────────────────────
P = cell2table(rows, 'VariableNames', head);
ok = ~isnan(P.n_removed);
S = cell(0, 9);
for g = {'NH','CI'}
    for c = {'EO','EC'}
        m = ok & strcmp(P.group, g{1}) & strcmp(P.condition, c{1});
        S(end+1, :) = {g{1}, c{1}, sum(m), ...
            msd(P.n_auto(m)), msd(P.n_manual(m)), msd(P.n_removed(m)), ...
            sprintf('%d-%d', min(P.n_removed(m)), max(P.n_removed(m))), ...
            msd(P.pct_ICs_removed(m)), msd(P.seconds(m))}; %#ok<AGROW>
    end
end
S = cell2table(S, 'VariableNames', {'group','condition','n_files','auto_mean_SD', ...
    'manual_mean_SD','total_mean_SD','total_range','pct_ICs_mean_SD','seconds_mean_SD'});
disp(S)

C = cell2table(chk, 'VariableNames', {'folder','subject','ICs_manual_in_file', ...
    'ICs_agreed_in_review','reason_in_file'});
if isempty(chk)
    fprintf('Check: all manual decisions match the review.\n');
else
    fprintf('\nCheck: %d recordings differ from the review (sheet "check"):\n', height(C));
    disp(C)
end

if ~isempty(redo)
    fprintf('\n%d CI files removed other automatic ICs than the reviewed file:\n', numel(redo));
    fprintf('  %s\n', redo{:});
    fprintf(['Fix: delete these .set/.fdt files, run script4_manual_IC_review again and answer y\n' ...
             '(script 3 now takes the automatic ICs from the reviewed _ADJeye_ICL file).\n']);
else
    fprintf('All CI _MAN files have the same automatic ICs as the reviewed files.\n');
end

%% ── WRITE ───────────────────────────────────────────────────────────────
if isfile(OUT_FILE)
    try, delete(OUT_FILE); catch
        OUT_FILE = strrep(OUT_FILE, '.xlsx', ['_' datestr(now, 'HHMMSS') '.xlsx']);
    end
end
writetable(P, OUT_FILE, 'Sheet', 'per_file');
writetable(S, OUT_FILE, 'Sheet', 'by_group');
if isempty(chk), C = cell2table({'all manual decisions match the review'}, 'VariableNames', {'check'}); end
writetable(C, OUT_FILE, 'Sheet', 'check');
fprintf('\n[DONE] %s\n', OUT_FILE);

%% ═══════════════════════════════════════════════════════════════════════
function v = get_field(M, f)
    v = [];
    if isfield(M, f), v = unique(M.(f)(:)'); end
end

function t = msd(x)
    x = x(~isnan(x));
    if isempty(x), t = ''; return; end
    t = sprintf('%.1f (%.1f)', mean(x), std(x));
end
