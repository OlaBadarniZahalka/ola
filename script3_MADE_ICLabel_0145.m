% =========================================================================
%  script3_MADE_ICLabel_0145.m
%  Same as script2_MADE_0145.m (MADE pipeline, Debnath et al., 2020,
%  Psychophysiology 57:e13580), plus ICLabel (Pion-Tonachini et al., 2019,
%  NeuroImage 198:181-197) at step 5:
%    an IC is removed if ICLabel gives it >= 0.8 probability for Eye or
%    Muscle (as in the MS resting-state analysis, IC_rejection_log.mat, and
%    Litwinczuk et al. 2026, bioRxiv 10.64898/2026.09.28.754984).
%    plus the eye ICs (blink, horizontal, vertical) of adjusted-ADJUST
%    (ADJUST_MODE = 'eye'; ICLabel alone misses many eye ICs in children).
%  Why: in the script-2 output, muscle (EMG) remained in T7/T8/F3/F4/Fp
%  (flat spectrum above 16 Hz); adjusted-ADJUST does not look for muscle ICs.
%
%  The ICA is NOT recomputed: it is loaded from <id><part>_MADE_ICA.mat
%  (saved by script 2). Subjects without that file get a new ICA (slow).
%
%  For manual checks, the report also gives, per subject:
%   - how many ICs ICLabel would flag at 0.7, 0.8 and 0.9 (Litwinczuk et al.
%     compared 70-90% per participant), and their class
%   - the 2-40 Hz log-log spectral slope at T7 T8 F3 F4 F7 F8 Fz after cleaning;
%     a slope flatter than -1 suggests muscle left -> check this subject by eye
%
%  Input : <id><part>_ucbip_hlpfilt0145.set          (from script 1)
%          <id><part>_MADE_ICA.mat                   (from script 2)
%  Output: <id><part>_ucbip_hlpfilt0145_MADE_ICL.set (2-s epochs, clean,
%          26 channels, average reference) + MADE_ICL_report_0145_<date_time>.csv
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
%      ICLabel >= 0.8 marks eye and muscle ICs; ICLabel ICs are removed,
%      ADJUST eye ICs removed with ADJUST_MODE = 'eye', all ADJUST ICs with 'all' [11]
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
% If the script is run from another folder (e.g. Downloads), use the usual place
if ~isfolder(fullfile(BASE_DIR, 'eeg_open_eye'))
    CODE_DIR = 'C:\Users\A\Dropbox\OlaEEG\eeganalysis\MatlabCodes';
    BASE_DIR = fileparts(CODE_DIR);
    fprintf('Data folders not next to this script; using %s\n', BASE_DIR);
end
if ~isfolder(fullfile(BASE_DIR, 'eeg_open_eye'))
    error(['Folder eeg_open_eye not found in %s. Save this script in ' ...
           '...\eeganalysis\MatlabCodes and run it from there.'], BASE_DIR);
end

DATASETS = {
%   folder           name part        group   interpolation Excel (only for BADCHAN_SOURCE 'EXCEL'/'BOTH')
    'eeg_open_eye',  '_eeg_open',     'NH',   {'Interpolate_Channels_open_eye_new.xlsx'};
    'eeg_open_CI',   '_eeg_open_CI',  'CI',   {'Interpolate_Channels_open_CI_new.xlsx','Interpolate_Channels_open_eye_CI_new.xlsx'};
    'eeg_close_eye', '_eeg_close',    'NH',   {'Interpolate_Channels_close_eye_new.xlsx'};
    'eeg_close_CI',  '_eeg_close_CI', 'CI',   {'Interpolate_Channels_close_eye_CI_new.xlsx','Interpolate_Channels_close_CI_new.xlsx'};
};
SUBJECTS.NH = [2 3 4 6 7 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 28 29 30 31 32];
SUBJECTS.CI = 1:25;

TEST_ONLY = false;   % true = only NH 9 and 16, eyes open (ICA already saved for them)
                     % false = all subjects
if TEST_ONLY
    SUBJECTS.NH = [9 16]; SUBJECTS.CI = [];
    DATASETS = DATASETS(strcmp(DATASETS(:,1), 'eeg_open_eye'), :);
end

IN_TAG  = '_ucbip_hlpfilt0145';
OUT_TAG = '_ucbip_hlpfilt0145_MADE_ICL';

% Manual IC review (script4_manual_IC_review.m writes MANUAL_FILE)
% false = automatic only (ADJUST + ICLabel), all subjects -> _MADE_ICL
% true  = only the subjects in MANUAL_FILE; their manual ICs are removed too
%         -> new files _MADE_ICL_MAN (the automatic files are kept)
% Script 4 sets this for you at its end (you answer y); nothing to change here.
MANUAL_ONLY = strcmp(getenv('MADE_MANUAL_ONLY'), '1');
setenv('MADE_MANUAL_ONLY', '');
MANUAL_FILE = fullfile(CODE_DIR, 'manual_IC_decisions.csv');
if MANUAL_ONLY, OUT_TAG = '_ucbip_hlpfilt0145_MADE_ICL_MAN'; end

% Which adjusted-ADJUST ICs are removed together with the ICLabel ICs.
% Each mode writes its own files and report, so the versions can be compared.
%   'eye' : adjusted-ADJUST blink + eye-movement ICs + ICLabel   -> _ADJeye_ICL
%   'all' : all adjusted-ADJUST ICs (also discontinuity) + ICLabel -> _MADE_ICL
%   'off' : ICLabel only                                         -> _ICLonly
%   (ICLabel only lost 30-65% of the epochs in children: blinks stay in Fp/F7/F8)
ADJUST_MODE = 'eye';
ADJ_TAG = struct('eye','_ADJeye_ICL', 'all','_MADE_ICL', 'off','_ICLonly');
OUT_TAG = strrep(OUT_TAG, '_MADE_ICL', ADJ_TAG.(ADJUST_MODE));
MANUAL_FILE = fullfile(CODE_DIR, ['manual_IC_decisions' ADJ_TAG.(ADJUST_MODE) '.csv']);  % one file per mode

% ICLabel (classes: 1 Brain 2 Muscle 3 Eye 4 Heart 5 Line Noise 6 Channel Noise 7 Other)
ICL_THRESHOLD = 0.8;          % >= this probability in an artifact class -> removed
ICL_ARTIFACT  = [2 3];        % Muscle, Eye only (as in the MS analysis); 2:6 adds Heart, Line, Channel Noise
ICL_CHECK     = [0.7 0.8 0.9];% counts saved in the report, for manual checks

% Spectral check after cleaning (report only, nothing is removed)
QC_CHANS = {'T7','T8','F3','F4','F7','F8','Fz'};
QC_FREQ  = [2 40];            % Hz, log-log slope
QC_FLAG  = -1;                % slope flatter (greater) than this -> flagged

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

SKIP_DONE = false;              % false = redo every subject, so the report of this run has all of them
                                % (true = skip subjects whose output already exists)
ONLY_SAVED_ICA = true;          % true = only subjects whose ICA script 2 already saved;
                                % the others are skipped (run this script again later).
                                % Lets this script run while script 2 is still running.
                                % false = subjects without a saved ICA get a new ICA here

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
if ~exist('iclabel', 'file')
    error('ICLabel plugin not found. EEGLAB menu: File > Manage EEGLAB extensions > ICLabel > Install.');
end
% Without the Signal Processing Toolbox, ICLabel needs its own resample
% fallback (in eeg_autocorr_welch.m since ICLabel 1.6-1.7).
if exist('resample') ~= 2 %#ok<EXIST>
    txt = fileread(which('eeg_autocorr_welch'));
    if ~contains(txt, 'myresample')
        error(['Your ICLabel version needs the Signal Processing Toolbox (resample). ' ...
               'Update ICLabel: EEGLAB menu File > Manage EEGLAB extensions > ICLabel > Update, ' ...
               'then restart MATLAB and run again.']);
    end
end

REPORT_DIR = fullfile(CODE_DIR, 'MADE_reports');
if ~isfolder(REPORT_DIR), mkdir(REPORT_DIR); end
% one report per run (subjects done in an earlier run show DONE_BEFORE; their
% values are in the earlier report file)
REPORT_FILE = fullfile(CODE_DIR, ['MADE_ICL_report_0145_' datestr(now, 'yyyymmdd_HHMM') '.csv']);
man = {};
if MANUAL_ONLY
    REPORT_FILE = strrep(REPORT_FILE, 'MADE_ICL_report', 'MADE_ICL_MAN_report');
    man = read_manual(MANUAL_FILE);
    fprintf('Manual IC decisions: %d subjects in %s\n', size(man,1), MANUAL_FILE);
end
REPORT_FILE = strrep(REPORT_FILE, 'MADE_ICL', ADJ_TAG.(ADJUST_MODE)(2:end));

rep_head = {'folder','subject','status','faster_bad','excel_bad','ica_prep_bad', ...
            'n_bad_total','flag_gt10pct_bad','ica_seconds','n_ICs','ICs_removed', ...
            'epochs_before','epochs_after','pct_kept','note', ...
            'ICs_ADJUST','ICs_ICLabel','ICLabel_classes', ...
            'n_ICL_070','n_ICL_080','n_ICL_090'};
for q = 1:numel(QC_CHANS), rep_head{end+1} = ['slope_' QC_CHANS{q}]; end %#ok<SAGROW>
rep_head{end+1} = 'slope_flag';
rep_head{end+1} = 'ICs_manual';
rep_head{end+1} = 'pct_var_removed';        % % of signal variance in the ICs removed here
rep_head{end+1} = 'pct_var_ADJUST_ICLabel';  % same if ADJUST + ICLabel ICs were removed
C_FLAG = numel(rep_head) - 3;  C_MAN = numel(rep_head) - 2;
C_VAR  = numel(rep_head) - 1;  C_VAR2 = numel(rep_head);
rep = cell(0, numel(rep_head));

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
        r = [{folder, s, '', '', '', '', NaN, false, NaN, NaN, '', NaN, NaN, NaN, ''}, ...
             {'', '', '', NaN, NaN, NaN}, num2cell(NaN(1, numel(QC_CHANS))), {'', '', NaN, NaN}];

        if MANUAL_ONLY && isempty(get_manual(man, folder, s, true)), continue; end
        if ~isfile(fullfile(sub_path, in_name))
            fprintf('[SKIP] not found: %s\n', fullfile(sub_path, in_name));
            r{3} = 'MISSING';  rep(end+1,:) = r;  continue
        end
        ica_file = fullfile(sub_path, [id part '_MADE_ICA.mat']);
        if (ONLY_SAVED_ICA || TEST_ONLY) && ~ica_ready(ica_file)
            fprintf('[NO ICA YET] %s %s (run again when script 2 has done it)\n', folder, id);
            r{3} = 'NO_ICA_YET';  rep(end+1,:) = r;  continue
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
            if ica_ready(ica_file)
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
            badICs = [];  adj_eye = [];
            if size(EEG.icaweights,1) == size(EEG.icaweights,2)
                E1 = eeg_regepochs(EEG, 'recurrence', 1, 'limits', [0 1], 'rmbase', NaN, 'eventtype', '999');
                E1 = eeg_checkset(E1);
                [badICs, adj_h, adj_v, adj_b, adj_d] = adjusted_ADJUST(E1, fullfile(REPORT_DIR, [id part '_adjust_report']));
                adj_eye = unique([adj_h(:)' adj_v(:)' adj_b(:)']);  adj_eye = adj_eye(adj_eye > 0);
                r{15} = sprintf('ADJUST eye: %s | discontinuity: %s', num2str(adj_eye), num2str(unique(adj_d(:)')));
                close all; clear E1
            else
                r{15} = 'rank < channels: ADJUST skipped, choose ICs by hand';
                warning('%s %s: %s', folder, id, r{15});
            end
            adjICs = unique(badICs(:)');
            adjICs_found = adjICs;              % kept for the report
            switch ADJUST_MODE
                case 'eye', adjICs = adj_eye;
                case 'off', adjICs = [];
            end

            %% 5b. ICLabel (continuous 0.1-45 Hz data, same ICA)
            EEG = iclabel(EEG, 'default');
            P = EEG.etc.ic_classification.ICLabel.classifications;   % n_IC x 7
            cls = EEG.etc.ic_classification.ICLabel.classes;
            [pmax, cmax] = max(P(:, ICL_ARTIFACT), [], 2);
            iclICs = find(pmax >= ICL_THRESHOLD)';
            n_chk = arrayfun(@(t) sum(pmax >= t), ICL_CHECK);
            desc = arrayfun(@(k) sprintf('%d:%s %.2f', k, cls{ICL_ARTIFACT(cmax(k))}, pmax(k)), ...
                            find(pmax >= min(ICL_CHECK))', 'UniformOutput', false);
            r{16} = num2str(adjICs_found);
            r{17} = num2str(iclICs);
            r{18} = strjoin(desc(:)', '; ');
            r{19} = n_chk(1);  r{20} = n_chk(2);  r{21} = n_chk(3);

            % Manual mode: remove exactly the automatic ICs of the reviewed
            % _ADJeye_ICL file (the manual choice was made on the ICs left there),
            % even if ADJUST / ICLabel give a slightly different list now.
            if MANUAL_ONLY
                auto_name = [id part strrep(OUT_TAG, '_MAN', '') '.set'];
                if isfile(fullfile(sub_path, auto_name))
                    A = pop_loadset('filename', auto_name, 'filepath', sub_path, 'loadmode', 'info');
                    a_adj = reshape(A.etc.MADE.badICs_ADJUST, 1, []);
                    a_icl = reshape(A.etc.MADE.badICs_ICLabel, 1, []);
                    if ~isequal(a_adj, reshape(adjICs, 1, [])) || ~isequal(a_icl, reshape(iclICs, 1, []))
                        fprintf('  note: automatic ICs now ADJUST [%s] ICLabel [%s]; using the reviewed ADJUST [%s] ICLabel [%s]\n', ...
                            num2str(adjICs), num2str(iclICs), num2str(a_adj), num2str(a_icl));
                        r{15} = [r{15} ' | auto ICs taken from reviewed file'];
                    end
                    adjICs = a_adj;  iclICs = a_icl;  r{17} = num2str(iclICs);
                    clear A
                else
                    warning('%s %s: reviewed file %s not found, automatic ICs recomputed', folder, id, auto_name);
                end
            end

            manICs = [];
            if MANUAL_ONLY
                manICs = get_manual(man, folder, s, false);
                bad_man = manICs(manICs < 1 | manICs > n_ic);
                if ~isempty(bad_man), error('manual IC %d does not exist (n ICs = %d)', bad_man(1), n_ic); end
            end
            r{C_MAN} = num2str(manICs);
            EEG.etc.MADE.badICs_manual = manICs;
            badICs = unique([adjICs iclICs manICs]);
            r{11} = num2str(badICs);
            EEG.etc.MADE.badICs = badICs;
            EEG.etc.MADE.badICs_ADJUST  = adjICs;
            EEG.etc.MADE.badICs_ICLabel = iclICs;
            if numel(badICs) == n_ic, error('all ICs marked bad'); end
            v0 = sum(var(double(EEG.data), 0, 2));
            both = unique([adjICs_found iclICs manICs]);    % variance if ADJUST + ICLabel were removed
            if ~strcmp(ADJUST_MODE,'all') && ~isempty(both) && numel(both) < n_ic
                Et = pop_subcomp(EEG, both, 0);
                r{C_VAR2} = round(100 * (1 - sum(var(double(Et.data), 0, 2)) / v0), 1);  clear Et
            end
            if ~isempty(badICs)
                EEG = pop_subcomp(EEG, badICs, 0);
                EEG = eeg_checkset(EEG);
            end
            r{C_VAR} = round(100 * (1 - sum(var(double(EEG.data), 0, 2)) / v0), 1);
            if strcmp(ADJUST_MODE,'all'), r{C_VAR2} = r{C_VAR}; end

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

            %% spectral check (report only): 2-40 Hz log-log slope, Hann, 2-s epochs
            n = EEG.pnts;
            w = 0.5 - 0.5*cos(2*pi*(0:n-1)/(n-1));
            X = fft(double(EEG.data) .* w, [], 2);
            Pw = mean(abs(X).^2, 3);
            f = (0:n-1) * EEG.srate / n;
            fm = f >= QC_FREQ(1) & f <= QC_FREQ(2);
            flagged = {};
            for q = 1:numel(QC_CHANS)
                k = find(strcmpi({EEG.chanlocs.labels}, QC_CHANS{q}), 1);
                if isempty(k), continue; end
                pf = polyfit(log10(f(fm)), log10(Pw(k, fm)), 1);
                r{21+q} = round(pf(1), 2);
                if pf(1) > QC_FLAG, flagged{end+1} = QC_CHANS{q}; end %#ok<AGROW>
            end
            r{C_FLAG} = strjoin(flagged(:)', ' ');
            clear X Pw

            EEG.setname = [id part OUT_TAG];
            pop_saveset(EEG, 'filename', out_name, 'filepath', sub_path);
            r{3} = 'OK';
            fprintf(['[OK] %s | bad ch: %s | ICs ADJUST: %s | ICs ICLabel: %s | ICs manual: %s | ' ...
                     'variance removed %.1f%% | epochs %d -> %d (%.1f%%) | slope flag: %s\n'], ...
                    out_name, strjoin(all_bad, ' '), r{16}, r{17}, r{C_MAN}, r{C_VAR}, r{12}, r{13}, r{14}, r{C_FLAG});
        catch ME
            r{3} = 'FAILED';  r{15} = ME.message;
            fprintf(2, '[FAILED] %s %s: %s\n', folder, id, ME.message);
        end
        rep(end+1,:) = r; %#ok<AGROW>
        write_report(rep, rep_head, REPORT_FILE);    % saved after every subject
    end
end

write_report(rep, rep_head, REPORT_FILE);
fprintf('\n%d OK, %d failed, %d missing, %d without ICA yet. Report: %s\n', sum(strcmp(rep(:,3),'OK')), ...
        sum(strcmp(rep(:,3),'FAILED')), sum(strcmp(rep(:,3),'MISSING')), ...
        sum(strcmp(rep(:,3),'NO_ICA_YET')), REPORT_FILE);


%% ═══════════════════════════════════════════════════════════════════════
function ok = ica_ready(f)
% true if script 2 has finished saving the ICA in f (it is saved in two steps)
    ok = false;
    if ~isfile(f), return; end
    try
        v = who('-file', f);
        ok = all(ismember({'icaweights','icasphere','icawinv','icachansind','bad1'}, v));
    catch
        ok = false;
    end
end

function man = read_manual(f)
% manual_IC_decisions.csv (from script4_manual_IC_review.m) -> {folder, subject, ICs}
    man = cell(0, 3);
    if ~isfile(f), error('Manual IC file not found: %s (run script4_manual_IC_review first)', f); end
    T = readtable(f, 'Delimiter', ',', 'TextType', 'char', 'Format', '%s%f%s%s%s%s');
    for k = 1:height(T)
        ics = str2num(char(T.ICs_manual{k})); %#ok<ST2NM>
        man(end+1, :) = {T.folder{k}, T.subject(k), ics(:)'}; %#ok<AGROW>
    end
end

function ics = get_manual(man, folder, subj, as_flag)
% ICs chosen by hand for this subject; with as_flag, [] if the subject is not listed
    ics = [];
    k = find(strcmp(man(:,1), folder) & cellfun(@(x) isequal(x, subj), man(:,2)), 1, 'last');
    if isempty(k), return; end
    ics = man{k, 3};
    if as_flag, ics = true; end
end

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
