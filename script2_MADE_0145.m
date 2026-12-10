% =========================================================================
%  script2_MADE_0145.m
%  Automatic preprocessing after script 1, following the MADE pipeline
%  (Debnath et al., 2020, Psychophysiology 57:e13580) and its code
%  MADE_pipeline_v1_0.m (github.com/ChildDevLab/MADE-EEG-preprocessing-pipeline).
%  Replaces the old scripts 2-5 (ASR, manual cleaning, manual IC choice).
%
%  Input : <id><part>_ucbip_hlpfilt0145.set          (from script 1)
%  Output: <id><part>_ucbip_hlpfilt0145_MADE.set     (2-s epochs, clean,
%          26 channels, average reference) + MADE_report_0145.csv
%
%  Steps (MADE step number in brackets):
%   1. keep the 26 channels (electrodes near the implant removed, all subjects)
%   2. bad channels: FASTER, |z| > 3 [7]; removed now, interpolated at the end
%      (full channel list kept in EEG.etc.full_chanlocs, as in your first
%      script, Preprocessing_resting.m)
%   3. ICA on a copy [8-9]: 1 Hz high-pass, 1-s epochs; channels bad in
%      >20% of epochs removed; epochs > +-1000 uV or EMG (20-40 Hz, >30 dB)
%      removed; extended Infomax (runica, stop 1e-7)
%   4. ICA weights copied to the 0.1-45 Hz data [9]
%   5. adjusted-ADJUST marks blink, eye-movement and discontinuity ICs [10];
%      they are removed [11]
%   6. 2-s epochs [12]
%   7. +-125 uV (children, MADE Table 1) [14]:
%        - frontal channels Fp1 Fp2 F7 F8 over threshold -> epoch rejected
%        - other channels over threshold -> interpolated in that epoch only
%        - more than 10% of channels interpolated in an epoch -> rejected
%   8. channels removed in steps 2-3 interpolated (spherical) [15]
%   9. average reference [16]
%
%  Needed (EEGLAB extensions): firfilt, FASTER, ADJUST 1.1.1 (you have
%  firfilt and ADJUST; FASTER: EEGLAB menu File > Manage EEGLAB extensions,
%  search "FASTER", Install).  The adjusted-ADJUST files are in the folder
%  MADE_adjusted_ADJUST next to this script; they are added to the path below.
%
%  MADE paper, Limitations: "We do not recommend the use of MADE for EEG data
%  recorded with less than 32 channels". We have 26 channels: report this in
%  the methods and check the ADJUST figures (MADE_reports folder) by eye.
% =========================================================================

clear; clc;

%% ── 0. SETTINGS ─────────────────────────────────────────────────────────
CODE_DIR = fileparts(mfilename('fullpath'));
BASE_DIR = fileparts(CODE_DIR);              % ...\eeganalysis
% BASE_DIR = 'C:\Users\A\Dropbox\OlaEEG\eeganalysis';   % or set it by hand

DATASETS = {
%   folder           name part        group   interpolation Excel (only for BADCHAN_SOURCE 'EXCEL'/'BOTH')
    'eeg_open_eye',  '_eeg_open',     'NH',   {'Interpolate_Channels_open_eye_new.xlsx'};
    'eeg_open_CI',   '_eeg_open_CI',  'CI',   {'Interpolate_Channels_open_CI_new.xlsx','Interpolate_Channels_open_eye_CI_new.xlsx'};
    'eeg_close_eye', '_eeg_close',    'NH',   {'Interpolate_Channels_close_eye_new.xlsx'};
    'eeg_close_CI',  '_eeg_close_CI', 'CI',   {'Interpolate_Channels_close_eye_CI_new.xlsx','Interpolate_Channels_close_CI_new.xlsx'};
};
SUBJECTS.NH = [2 3 4 6 7 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 28 29 30 31 32];
SUBJECTS.CI = 1:25;

TEST_ONLY = true;    % true = only NH subject 2 (open + close), to check that everything works
                     % false = all subjects
if TEST_ONLY, SUBJECTS.NH = 2; SUBJECTS.CI = []; end

IN_TAG  = '_ucbip_hlpfilt0145';
OUT_TAG = '_ucbip_hlpfilt0145_MADE';

CHANNELS = {'Fp1','Fp2','F3','F4','F7','F8','FC3','FC4','FT7','FT8','C3','C4', ...
            'T7','T8','CP3','CP4','P3','P4','O1','O2','Fz','FCz','Cz','CPz','Pz','Oz'};

% Bad channels: 'FASTER' (MADE), 'EXCEL' (your visual lists) or 'BOTH' (union)
BADCHAN_SOURCE = 'FASTER';

% MADE values
ICA_HP          = 1;            % Hz, copy for ICA only
ICA_EPOCH       = 1;            % s
ICA_VOLT        = [-1000 1000]; % uV
ICA_EMG_DB      = [-100 30];    % dB
ICA_EMG_FREQ    = [20 40];      % Hz
ICA_CHAN_PCT    = 20;           % % of bad 1-s epochs -> channel removed
REST_EPOCH      = 2;            % s, no overlap
VOLT_THRESHOLD  = [-125 125];   % uV, children (MADE Table 1)
FRONTAL_CHANS   = {'Fp1','Fp2','F7','F8'};   % closest to the eyes (no EOG)
EPOCH_CHAN_PCT  = 10;           % % interpolated channels -> epoch rejected
MAX_BADCHAN_PCT = 10;           % % bad channels -> flag the subject

SKIP_DONE = true;               % skip subjects whose output already exists

%% ── EEGLAB, plugins ─────────────────────────────────────────────────────
if ~exist('pop_loadset', 'file')
    error('EEGLAB is not on the path. Run: addpath(''<eeglab folder>''); eeglab nogui');
end
eeglab nogui;
ensure_helpers(CODE_DIR);   % writes missing helper files, turns off spectopo figures
addpath(fullfile(CODE_DIR, 'MADE_adjusted_ADJUST'));
addpath(fullfile(CODE_DIR, 'MADE_compat'), '-end');   % nanmean, zscore ... if no Statistics Toolbox
if ~exist('pop_firws', 'file'),      error('firfilt plugin not found.'); end
if ~exist('adjusted_ADJUST', 'file'), error('MADE_adjusted_ADJUST folder not found next to this script.'); end
if ~exist('nanmean', 'file'),        error('MADE_compat folder not found next to this script.'); end
if ~exist('compute_GD_feat', 'file'), error('ADJUST plugin not found in eeglab/plugins.'); end
if ~exist('channel_properties', 'file')        % FASTER unzipped but not on the path
    h = dir(fullfile(fileparts(which('eeglab')), 'plugins', '**', 'channel_properties.m'));
    if ~isempty(h), addpath(h(1).folder); fprintf('FASTER added: %s\n', h(1).folder); end
end
if ~strcmpi(BADCHAN_SOURCE, 'EXCEL') && ~exist('channel_properties', 'file')
    error(['FASTER plugin not found. EEGLAB menu: File > Manage EEGLAB extensions > ' ...
           'search FASTER > Install, then run again.']);
end

REPORT_DIR = fullfile(CODE_DIR, 'MADE_reports');
if ~isfolder(REPORT_DIR), mkdir(REPORT_DIR); end
REPORT_FILE = fullfile(CODE_DIR, 'MADE_report_0145.csv');

rep = cell(0, 15);
rep_head = {'folder','subject','status','faster_bad','excel_bad','ica_prep_bad', ...
            'n_bad_total','flag_gt10pct_bad','ica_seconds','n_ICs','ICs_removed', ...
            'epochs_before','epochs_after','pct_kept','note'};

%% ── LOOP ────────────────────────────────────────────────────────────────
for d = 1:size(DATASETS, 1)
    folder = DATASETS{d,1};  part = DATASETS{d,2};  group = DATASETS{d,3};

    bad_tbl = {};
    if ~strcmpi(BADCHAN_SOURCE, 'FASTER')
        cand = DATASETS{d,4};  xls = '';
        for c = 1:numel(cand)
            if isfile(fullfile(CODE_DIR, cand{c})), xls = fullfile(CODE_DIR, cand{c}); break; end
        end
        if isempty(xls), error('No interpolation Excel for %s in %s', folder, CODE_DIR); end
        bad_tbl = readcell(xls);
        fprintf('Excel for %s: %s\n', folder, xls);
    end

    fprintf('\n=================== %s ===================\n', folder);
    for s = SUBJECTS.(group)
        id = num2str(s);
        sub_path = fullfile(BASE_DIR, folder, id);
        in_name  = [id part IN_TAG '.set'];
        out_name = [id part OUT_TAG '.set'];
        r = {folder, s, '', '', '', '', NaN, false, NaN, NaN, '', NaN, NaN, NaN, ''};

        if ~isfile(fullfile(sub_path, in_name))
            fprintf('[SKIP] not found: %s\n', fullfile(sub_path, in_name));
            r{3} = 'MISSING';  rep(end+1,:) = r;  continue
        end
        if SKIP_DONE && isfile(fullfile(sub_path, out_name))
            fprintf('[DONE before] %s\n', out_name);
            r{3} = 'DONE_BEFORE';  rep(end+1,:) = r;  continue
        end
        fprintf('\n--- %s %s ---\n', folder, id);

        try
            EEG = pop_loadset('filename', in_name, 'filepath', sub_path);
            EEG = eeg_checkset(EEG);

            %% 1. 26 channels
            labels = {EEG.chanlocs.labels};
            keep = [];
            for c = 1:numel(CHANNELS)
                k = find(strcmpi(labels, CHANNELS{c}), 1);
                if isempty(k), error('channel %s not in file', CHANNELS{c}); end
                keep(end+1) = k; %#ok<AGROW>
            end
            EEG = pop_select(EEG, 'channel', keep);
            EEG = eeg_checkset(EEG);
            EEG.etc.full_chanlocs = EEG.chanlocs;     % for interpolation at the end
            labels = {EEG.chanlocs.labels};

            %% 2-4. bad channels + ICA; saved per subject, so a rerun skips them
            ica_file = fullfile(sub_path, [id part '_MADE_ICA.mat']);
            if isfile(ica_file)
                S = load(ica_file);
                faster_bad = S.faster_bad;  excel_bad = S.excel_bad;  bad1 = S.bad1;
                ica_bad_labels = S.ica_bad_labels;
                r{4} = strjoin(labels(faster_bad), ' ');
                r{5} = strjoin(labels(excel_bad),  ' ');
                r{6} = strjoin(ica_bad_labels, ' ');
                r{9} = S.ica_seconds;
                if ~isempty(bad1), EEG = pop_select(EEG, 'nochannel', bad1); end
                if ~isempty(ica_bad_labels)
                    EEG = pop_select(EEG, 'nochannel', find(ismember({EEG.chanlocs.labels}, ica_bad_labels)));
                end
                EEG.icawinv = S.icawinv;  EEG.icasphere = S.icasphere;
                EEG.icaweights = S.icaweights;  EEG.icachansind = S.icachansind;
                EEG.icaact = [];
                EEG = eeg_checkset(EEG);
                fprintf('ICA loaded from %s\n', ica_file);
            else
                %% 2. bad channels (MADE step 7: FASTER on a Cz-referenced copy)
                faster_bad = [];  excel_bad = [];
                if ~strcmpi(BADCHAN_SOURCE, 'EXCEL')
                    ref_chan = find(strcmpi(labels, 'Cz'));
                    tmp = pop_reref(EEG, ref_chan, 'keepref', 'on');
                    props = channel_properties(tmp, 1:tmp.nbchan, ref_chan);
                    faster_bad = find(min_z(props) == 1)';
                    faster_bad = faster_bad(faster_bad ~= ref_chan);   % as in MADE
                    clear tmp
                end
                if ~strcmpi(BADCHAN_SOURCE, 'FASTER')
                    excel_bad = get_bad_channels(bad_tbl, s, labels);
                end
                bad1 = unique([faster_bad excel_bad]);
                r{4} = strjoin(labels(faster_bad), ' ');
                r{5} = strjoin(labels(excel_bad),  ' ');
                if numel(bad1) >= EEG.nbchan - 1
                    error('all channels marked bad');
                end
                if ~isempty(bad1)
                    EEG = pop_select(EEG, 'nochannel', bad1);
                    EEG = eeg_checkset(EEG);
                end

                %% 3. ICA on a copy (MADE step 8-9)
                C = EEG;
                fl_order = 3.3 / (ICA_HP / C.srate);
                fl_order = floor(fl_order) + mod(floor(fl_order), 2);   % even
                C = pop_firws(C, 'fcutoff', ICA_HP/2, 'ftype', 'highpass', 'wtype', 'hamming', ...
                              'forder', fl_order, 'minphase', 0);
                C = eeg_regepochs(C, 'recurrence', ICA_EPOCH, 'limits', [0 ICA_EPOCH], ...
                                  'rmbase', NaN, 'eventtype', '999');
                C = eeg_checkset(C);

                % channels with > 20% artifacted 1-s epochs
                n_ep = C.trials;  ica_bad = [];
                for ch = 1:C.nbchan
                    C = pop_eegthresh(C, 1, ch, ICA_VOLT(1), ICA_VOLT(2), C.xmin, C.xmax, 0, 0);
                    C = pop_rejspec(C, 1, 'elecrange', ch, 'method', 'fft', 'threshold', ICA_EMG_DB, ...
                                    'freqlimits', ICA_EMG_FREQ, 'eegplotplotallrej', 0, 'eegplotreject', 0);
                    C = eeg_rejsuperpose(C, 1, 1, 1, 1, 1, 1, 1, 1);
                    if sum(C.reject.rejglobal) > n_ep * ICA_CHAN_PCT/100
                        ica_bad(end+1) = ch; %#ok<AGROW>
                    end
                end
                ica_bad_labels = {EEG.chanlocs(ica_bad).labels};
                r{6} = strjoin(ica_bad_labels, ' ');
                if numel(ica_bad) >= C.nbchan - 1
                    error('all channels bad in ICA preparation');
                end
                if ~isempty(ica_bad)
                    C   = pop_select(C,   'nochannel', ica_bad);
                    EEG = pop_select(EEG, 'nochannel', ica_bad);
                    EEG = eeg_checkset(EEG);
                end

                % epochs > +-1000 uV or EMG in any channel
                C = pop_eegthresh(C, 1, 1:C.nbchan, ICA_VOLT(1), ICA_VOLT(2), C.xmin, C.xmax, 0, 0);
                C = pop_rejspec(C, 1, 'elecrange', 1:C.nbchan, 'method', 'fft', 'threshold', ICA_EMG_DB, ...
                                'freqlimits', ICA_EMG_FREQ, 'eegplotplotallrej', 0, 'eegplotreject', 0);
                C = eeg_rejsuperpose(C, 1, 1, 1, 1, 1, 1, 1, 1);
                C = pop_rejepoch(C, C.reject.rejglobal, 0);
                r{9} = C.trials * ICA_EPOCH;

                C = pop_runica(C, 'icatype', 'runica', 'extended', 1, 'stop', 1E-7, 'interrupt', 'off');

                %% 4. copy weights to the 0.1-45 Hz data
                EEG.icawinv     = C.icawinv;
                EEG.icasphere   = C.icasphere;
                EEG.icaweights  = C.icaweights;
                EEG.icachansind = C.icachansind;
                EEG.icaact      = [];
                EEG = eeg_checkset(EEG);
                clear C
                ica_seconds = r{9};
                save(ica_file, 'faster_bad', 'excel_bad', 'bad1', 'ica_bad_labels', 'ica_seconds');
                icawinv = EEG.icawinv; icasphere = EEG.icasphere; icaweights = EEG.icaweights; icachansind = EEG.icachansind; %#ok<NASGU>
                save(ica_file, 'icawinv', 'icasphere', 'icaweights', 'icachansind', '-append');
            end
            n_ic = size(EEG.icaweights, 1);
            r{10} = n_ic;

            %% 5. adjusted-ADJUST (MADE step 10-11)
            badICs = [];
            if size(EEG.icaweights,1) == size(EEG.icaweights,2)
                E1 = eeg_regepochs(EEG, 'recurrence', 1, 'limits', [0 1], 'rmbase', NaN, 'eventtype', '999');
                E1 = eeg_checkset(E1);
                badICs = adjusted_ADJUST(E1, fullfile(REPORT_DIR, [id part '_adjust_report']));
                close all; clear E1
            else
                r{15} = 'rank < channels: ADJUST skipped, choose ICs by hand';
                warning('%s %s: %s', folder, id, r{15});
            end
            badICs = unique(badICs(:)');
            r{11} = num2str(badICs);
            EEG.etc.MADE.badICs = badICs;
            if numel(badICs) == n_ic, error('all ICs marked bad'); end
            if ~isempty(badICs)
                EEG = pop_subcomp(EEG, badICs, 0);
                EEG = eeg_checkset(EEG);
            end

            %% 6. 2-s epochs
            EEG = eeg_regepochs(EEG, 'recurrence', REST_EPOCH, 'limits', [0 REST_EPOCH], ...
                                'rmbase', NaN, 'eventtype', 'rest');
            EEG = eeg_checkset(EEG);
            r{12} = EEG.trials;

            %% 7. +-125 uV: frontal -> reject; others -> interpolate in epoch
            labels_now = {EEG.chanlocs.labels};
            fr_idx = find(ismember(lower(labels_now), lower(FRONTAL_CHANS)));
            bad_ep = false(1, EEG.trials);
            for ch = fr_idx
                EEG = pop_eegthresh(EEG, 1, ch, VOLT_THRESHOLD(1), VOLT_THRESHOLD(2), EEG.xmin, EEG.xmax, 0, 0);
                EEG = eeg_rejsuperpose(EEG, 1, 1, 1, 1, 1, 1, 1, 1);
                bad_ep = bad_ep | logical(EEG.reject.rejglobal);
            end
            if sum(bad_ep) >= EEG.trials - 1, error('all epochs bad (frontal channels)'); end
            EEG = pop_rejepoch(EEG, bad_ep, 0);

            badM = false(EEG.nbchan, EEG.trials);
            for ch = 1:EEG.nbchan
                EEG = pop_eegthresh(EEG, 1, ch, VOLT_THRESHOLD(1), VOLT_THRESHOLD(2), EEG.xmin, EEG.xmax, 0, 0);
                EEG = eeg_rejsuperpose(EEG, 1, 1, 1, 1, 1, 1, 1, 1);
                badM(ch,:) = logical(EEG.reject.rejglobal);
            end
            tmpData = EEG.data;
            for e = find(any(badM, 1))
                Ee = pop_select(EEG, 'trial', e);
                Ee = eeg_interp(Ee, find(badM(:,e))');
                tmpData(:,:,e) = Ee.data;
            end
            EEG.data = tmpData;  clear tmpData Ee
            bad_ep = sum(badM, 1) > round(EPOCH_CHAN_PCT/100 * EEG.nbchan);
            if sum(bad_ep) >= EEG.trials - 1, error('all epochs bad (interpolation)'); end
            EEG = pop_rejepoch(EEG, bad_ep, 0);
            EEG = eeg_checkset(EEG);
            r{13} = EEG.trials;
            r{14} = round(100 * r{13} / r{12}, 1);

            %% 8. interpolate removed channels, 9. average reference
            EEG = eeg_interp(EEG, EEG.etc.full_chanlocs, 'spherical');
            EEG = pop_reref(EEG, []);
            EEG = eeg_checkset(EEG);

            all_bad = [labels(bad1) ica_bad_labels];
            r{7} = numel(all_bad);
            r{8} = numel(all_bad) > MAX_BADCHAN_PCT/100 * numel(CHANNELS);
            EEG.etc.MADE.bad_channels = all_bad;

            EEG.setname = [id part OUT_TAG];
            pop_saveset(EEG, 'filename', out_name, 'filepath', sub_path);
            r{3} = 'OK';
            fprintf('[OK] %s | bad ch: %s | ICs removed: %s | epochs %d -> %d (%.1f%%)\n', ...
                    out_name, strjoin(all_bad, ' '), r{11}, r{12}, r{13}, r{14});
        catch ME
            r{3} = 'FAILED';  r{15} = ME.message;
            fprintf(2, '[FAILED] %s %s: %s\n', folder, id, ME.message);
        end
        rep(end+1,:) = r; %#ok<AGROW>
        write_report(rep, rep_head, REPORT_FILE);    % saved after every subject
    end
end

write_report(rep, rep_head, REPORT_FILE);
fprintf('\n%d OK, %d failed, %d missing. Report: %s\n', sum(strcmp(rep(:,3),'OK')), ...
        sum(strcmp(rep(:,3),'FAILED')), sum(strcmp(rep(:,3),'MISSING')), REPORT_FILE);


%% ═══════════════════════════════════════════════════════════════════════
function write_report(rep, head, f)
    T = cell2table(rep, 'VariableNames', head);
    try
        writetable(T, f);
    catch
        f2 = strrep(f, '.csv', ['_' datestr(now, 'HHMMSS') '.csv']);
        writetable(T, f2);
        fprintf('(report file open in Excel, saved to %s)\n', f2);
    end
end

function bad = get_bad_channels(tbl, subj, labels)
% Row of this subject in the Excel table -> channel indices.
% Accepts numbers ("3 12"), names ("T7 P3"), or empty/none.
    bad = [];
    for r = 1:size(tbl, 1)
        v = tbl{r, 1};
        if ischar(v) || isstring(v), v = str2double(v); end
        if ~isnumeric(v) || isempty(v) || v ~= subj, continue; end
        x = tbl{r, 2};
        if isnumeric(x)
            if all(~isnan(x)), bad = x(:)'; end
        elseif ischar(x) || isstring(x)
            x = strtrim(char(x));
            if isempty(x) || strcmpi(x, 'none'), return; end
            nums = str2num(x); %#ok<ST2NM>
            if ~isempty(nums)
                bad = nums(:)';
            else
                names = regexp(x, '[,;\s]+', 'split');
                names = names(~cellfun(@isempty, names));
                for n = 1:numel(names)
                    k = find(strcmpi(labels, names{n}), 1);
                    if isempty(k), error('bad channel "%s" (Excel) not found', names{n}); end
                    bad(end+1) = k; %#ok<AGROW>
                end
            end
        end
        bad = bad(bad >= 1 & bad <= numel(labels));
        return
    end
end

function ensure_helpers(code_dir)
% Writes the helper functions that MADE needs on this computer, if missing:
%  MADE_compat: stand-ins for Statistics / Signal Processing Toolbox functions
%  (nanmean, nanmedian, nanstd, nanvar, zscore, fitlm, pdist, findpeaks);
%  MADE_adjusted_ADJUST: trim_and_mean, trim_and_max (local functions of ADJUST.m).
% Also makes spectopo in MARA_extract_time_freq_features.m run without figures.
    H = struct('dir', {}, 'name', {}, 'txt', {});
    H(end+1) = struct('dir', 'MADE_compat', 'name', 'nanmean', 'txt', {{ ...
        'function m = nanmean(x, dim)' ...
        '% Mean ignoring NaN (stand-in for the Statistics Toolbox function).' ...
        'if nargin < 2, m = mean(x, ''omitnan''); else, m = mean(x, dim, ''omitnan''); end' ...
        'end' }});
    H(end+1) = struct('dir', 'MADE_compat', 'name', 'nanmedian', 'txt', {{ ...
        'function m = nanmedian(x, dim)' ...
        '% Median ignoring NaN (stand-in for the Statistics Toolbox function).' ...
        'if nargin < 2, m = median(x, ''omitnan''); else, m = median(x, dim, ''omitnan''); end' ...
        'end' }});
    H(end+1) = struct('dir', 'MADE_compat', 'name', 'nanstd', 'txt', {{ ...
        'function s = nanstd(x, flag, dim)' ...
        '% Standard deviation ignoring NaN (stand-in for the Statistics Toolbox function).' ...
        'if nargin < 2 || isempty(flag), flag = 0; end' ...
        'if nargin < 3, s = std(x, flag, ''omitnan''); else, s = std(x, flag, dim, ''omitnan''); end' ...
        'end' }});
    H(end+1) = struct('dir', 'MADE_compat', 'name', 'nanvar', 'txt', {{ ...
        'function v = nanvar(x, w, dim)' ...
        '% Variance ignoring NaN (stand-in for the Statistics Toolbox function).' ...
        'if nargin < 2 || isempty(w), w = 0; end' ...
        'if nargin < 3, v = var(x, w, ''omitnan''); else, v = var(x, w, dim, ''omitnan''); end' ...
        'end' }});
    H(end+1) = struct('dir', 'MADE_compat', 'name', 'zscore', 'txt', {{ ...
        'function [z, mu, sigma] = zscore(x, flag, dim)' ...
        '% Standardized z-scores (stand-in for the Statistics Toolbox function).' ...
        'if nargin < 2 || isempty(flag), flag = 0; end' ...
        'if nargin < 3' ...
        '    dim = find(size(x) ~= 1, 1);' ...
        '    if isempty(dim), dim = 1; end' ...
        'end' ...
        'mu = mean(x, dim);' ...
        'sigma = std(x, flag, dim);' ...
        's0 = sigma; s0(s0 == 0) = 1;' ...
        'z = (x - mu) ./ s0;' ...
        'end' }});
    H(end+1) = struct('dir', 'MADE_compat', 'name', 'fitlm', 'txt', {{ ...
        'function lm = fitlm(x, y)' ...
        '% Minimal stand-in for the Statistics Toolbox fitlm(x,y), only for' ...
        '% MARA_extract_time_freq_features.m, which uses lm.Residuals.Standardized.' ...
        '% Ordinary least squares with intercept; standardized residual =' ...
        '% residual / sqrt(MSE*(1-leverage)), as defined by fitlm.' ...
        'x = x(:); y = y(:);' ...
        'n = numel(y);' ...
        'X = [ones(n,1) x];' ...
        'b = X \ y;' ...
        'r = y - X*b;' ...
        'h = sum((X / (X''*X)) .* X, 2);          % leverage, diag of hat matrix' ...
        'mse = sum(r.^2) / (n - size(X,2));' ...
        'lm.Coefficients.Estimate = b;' ...
        'lm.Residuals.Raw = r;' ...
        'lm.Residuals.Standardized = r ./ sqrt(mse * (1 - h));' ...
        'end' }});
    H(end+1) = struct('dir', 'MADE_compat', 'name', 'pdist', 'txt', {{ ...
        'function d = pdist(X, metric)' ...
        '% Stand-in for the Statistics Toolbox pdist(X,''euclidean''): distances' ...
        '% between all row pairs, in the order (1,2), (1,3), then (2,3) and so on' ...
        'if nargin > 1 && ~strcmpi(metric, ''euclidean'')' ...
        '    error(''pdist stand-in: only euclidean is supported'');' ...
        'end' ...
        'n = size(X,1);' ...
        'd = zeros(1, n*(n-1)/2);' ...
        'k = 0;' ...
        'for i = 1:n-1' ...
        '    for j = i+1:n' ...
        '        k = k + 1;' ...
        '        d(k) = sqrt(sum((X(i,:) - X(j,:)).^2));' ...
        '    end' ...
        'end' ...
        'end' }});
    H(end+1) = struct('dir', 'MADE_compat', 'name', 'findpeaks', 'txt', {{ ...
        'function [pks, locs, widths, proms] = findpeaks(y, x)' ...
        '% Stand-in for the Signal Processing Toolbox findpeaks(y,x) with default' ...
        '% options, only for MARA_extract_time_freq_features.m:' ...
        '%  - peaks: samples higher than both neighbours (first sample of a flat top);' ...
        '%    end points are never peaks' ...
        '%  - prominence: height above the higher of the two bases, each base being' ...
        '%    the minimum between the peak and the nearest higher sample on that side' ...
        '%    (or the signal end)' ...
        '%  - width: at half prominence, between the linearly interpolated crossings' ...
        '%    of the reference line inside the base interval' ...
        'y = y(:)''; n = numel(y);' ...
        'if nargin < 2, x = 1:n; end' ...
        'x = x(:)'';' ...
        'pks = []; locs = []; widths = []; proms = [];' ...
        'i = 2;' ...
        'while i <= n-1' ...
        '    if y(i) > y(i-1)' ...
        '        j = i;                                  % walk over a flat top' ...
        '        while j < n && y(j+1) == y(i), j = j + 1; end' ...
        '        if j < n && y(j+1) < y(i)' ...
        '            p = i;' ...
        '            % left interval: back to the nearest higher sample or the start' ...
        '            L = p; while L > 1 && y(L-1) <= y(p), L = L - 1; end' ...
        '            % right interval: on to the nearest higher sample or the end' ...
        '            R = j; while R < n && y(R+1) <= y(p), R = R + 1; end' ...
        '            [lmin, li] = min(y(L:p));  iLB = L + li - 1;' ...
        '            [rmin, ri] = min(y(p:R));  iRB = p + ri - 1;' ...
        '            base = max(lmin, rmin);' ...
        '            prom = y(p) - base;' ...
        '            ref = y(p) - prom/2;' ...
        '            k = p; while k > iLB && y(k) > ref, k = k - 1; end' ...
        '            xL = interp_x(x, y, k, k+1, ref);' ...
        '            k = p; while k < iRB && y(k) > ref, k = k + 1; end' ...
        '            xR = interp_x(x, y, k-1, k, ref);' ...
        '            pks(end+1) = y(p); locs(end+1) = x(p); %#ok<AGROW>' ...
        '            proms(end+1) = prom; widths(end+1) = xR - xL; %#ok<AGROW>' ...
        '        end' ...
        '        i = j + 1;' ...
        '    else' ...
        '        i = i + 1;' ...
        '    end' ...
        'end' ...
        'end' ...
        '' ...
        'function xc = interp_x(x, y, a, b, ref)' ...
        'if y(a) == y(b)' ...
        '    xc = x(a);' ...
        'else' ...
        '    xc = x(a) + (ref - y(a)) * (x(b) - x(a)) / (y(b) - y(a));' ...
        'end' ...
        'end' }});
    H(end+1) = struct('dir', 'MADE_adjusted_ADJUST', 'name', 'trim_and_mean', 'txt', {{ ...
        'function dato = trim_and_mean(vettore)' ...
        '% From ADJUST 1.1.1 (Mognon et al., 2011), where it is a local function of' ...
        '% ADJUST.m and so cannot be called by adjusted_ADJUST.m. Copied unchanged:' ...
        '% mean after removing the highest 1% of values.' ...
        'dim = floor(.01*size(vettore,2));' ...
        'tmp = sort(vettore);' ...
        'dato = mean(tmp(1:(length(vettore)-dim)));' ...
        'end' }});
    H(end+1) = struct('dir', 'MADE_adjusted_ADJUST', 'name', 'trim_and_max', 'txt', {{ ...
        'function dato = trim_and_max(vettore)' ...
        '% From ADJUST 1.1.1 (Mognon et al., 2011), where it is a local function of' ...
        '% ADJUST.m and so cannot be called by adjusted_ADJUST.m. Copied unchanged:' ...
        '% max after removing the highest 1% of values.' ...
        'dim = floor(.01*size(vettore,2));' ...
        'tmp = sort(vettore);' ...
        'dato = max(tmp(1:(length(vettore)-dim)));' ...
        'end' }});
    for k = 1:numel(H)
        d = fullfile(code_dir, H(k).dir);
        if ~isfolder(d), mkdir(d); end
        f = fullfile(d, [H(k).name '.m']);
        if ~isfile(f)
            fid = fopen(f, 'w'); fprintf(fid, '%s\n', H(k).txt{:}); fclose(fid);
            fprintf('written: %s\n', f);
        end
    end
    m = fullfile(code_dir, 'MADE_adjusted_ADJUST', 'MARA_extract_time_freq_features.m');
    if isfile(m)
        t = fileread(m);
        old = 'spectopo(icacomps(ic,:), fs, fs);';
        if contains(t, old)
            t = strrep(t, old, 'spectopo(icacomps(ic,:), fs, fs, ''plot'', ''off'');');
            fid = fopen(m, 'w'); fwrite(fid, t); fclose(fid);
            fprintf('spectopo figures turned off in %s\n', m);
        end
    end
    rehash;
end
