% =========================================================================
%  script2_select_interp_reref_ASR_0145.m
%  Script #2 (new version): channel selection, interpolation, average
%  reference and automatic cleaning (clean_rawdata / ASR)
%
%  Same steps and settings as your old Script2_ArtifactRejection, run on the
%  new 0.1-45 Hz files from script 1, for all 4 datasets in one go:
%      1. load        <id><cond>_ucbip_hlpfilt0145.set
%      2. keep the 26 channels (electrodes around the implant removed,
%         same 26 for NH and CI)
%      3. interpolate bad channels listed in the Excel file of the dataset
%      4. average reference
%      5. clean_rawdata (ASR burst criterion 20, window criterion 0.25,
%         same parameters as before)
%      6. save        <id><cond>_ucbip_hlpfilt0145_CH26_interp_reref_ASR.set
%
%  Script version: 3 (Excel files found automatically)
%
%  Excel files (one per dataset, in the MatlabCodes folder):
%      column 1 = subject number
%      column 2 = bad channels: numbers (position in the 26-channel data,
%                 as before, e.g. "3 12"), or names (e.g. "T7 P3"),
%                 or empty / none
% =========================================================================

close all; clearvars; clc;

%% ── SETTINGS ────────────────────────────────────────────────────────────
CODE_DIR = fileparts(mfilename('fullpath'));          % ...\eeganalysis\MatlabCodes
BASE_DIR = fileparts(CODE_DIR);                       % ...\eeganalysis

IN_TAG  = '_ucbip_hlpfilt0145';
OUT_TAG = '_ucbip_hlpfilt0145_CH26_interp_reref_ASR';

% folder, name part, group, interpolation Excel file(s)
% If several names are given, the first one that exists in MatlabCodes is used.
DATASETS = {
    'eeg_open_eye',  '_eeg_open',     'NH', {'Interpolate_Channels_open_eye_new.xlsx'};
    'eeg_open_CI',   '_eeg_open_CI',  'CI', {'Interpolate_Channels_open_CI_new.xlsx', 'Interpolate_Channels_open_eye_CI_new.xlsx'};
    'eeg_close_eye', '_eeg_close',    'NH', {'Interpolate_Channels_close_eye_new.xlsx'};
    'eeg_close_CI',  '_eeg_close_CI', 'CI', {'Interpolate_Channels_close_eye_CI_new.xlsx', 'Interpolate_Channels_close_CI_new.xlsx'};
};

SUBJECTS.NH = [2 3 4 6 7 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 28 29 30 31 32];
SUBJECTS.CI = 1:25;

CHANNELS_26 = {'Fp1','Fp2','F3','F4','F7','F8','FC3','FC4','FT7','FT8','C3','C4', ...
               'T7','T8','CP3','CP4','P3','P4','O1','O2','Fz','FCz','Cz','CPz','Pz','Oz'};

% clean_rawdata: identical to the old script
ASR_ARGS = {'FlatlineCriterion','off', 'ChannelCriterion','off', 'LineNoiseCriterion','off', ...
            'Highpass',[0.25 0.75], 'BurstCriterion',20, 'WindowCriterion',0.25, ...
            'BurstRejection','on', 'Distance','Euclidian', 'WindowCriterionTolerances',[-Inf 7]};

%% ── EEGLAB ───────────────────────────────────────────────────────────────
if ~exist('pop_loadset', 'file')
    error('EEGLAB is not on the path. Run: addpath(''<eeglab folder>''); eeglab nogui');
end
eeglab nogui;
fprintf('\nScript 2, version 3\nData folder: %s\n', BASE_DIR);

%% ── FIND THE EXCEL FILES FIRST ───────────────────────────────────────────
XLS_FILE = cell(size(DATASETS, 1), 1);
for d = 1:size(DATASETS, 1)
    cands = DATASETS{d, 4};
    for c = 1:numel(cands)
        if isfile(fullfile(CODE_DIR, cands{c}))
            XLS_FILE{d} = fullfile(CODE_DIR, cands{c});
            break
        end
    end
    if isempty(XLS_FILE{d})
        f = dir(fullfile(CODE_DIR, '*nterpolat*.xls*'));
        fprintf('Interpolation Excel files in %s:\n', CODE_DIR);
        fprintf('   %s\n', f.name);
        error('No interpolation Excel found for %s (tried: %s)', DATASETS{d, 1}, strjoin(cands, ', '));
    end
    fprintf('%-14s interpolation list: %s\n', DATASETS{d, 1}, XLS_FILE{d});
end

%% ── LOOP ─────────────────────────────────────────────────────────────────
summary = {};

for d = 1:size(DATASETS, 1)
    [folder, part, group] = DATASETS{d, 1:3};
    fprintf('\n===== %s =====\n', folder);
    bad_table = readcell(XLS_FILE{d});

    for s = SUBJECTS.(group)
        id       = num2str(s);
        sub_path = fullfile(BASE_DIR, folder, id);
        in_name  = [id part IN_TAG '.set'];
        out_name = [id part OUT_TAG '.set'];

        if ~isfile(fullfile(sub_path, in_name))
            fprintf('  [SKIP] not found: %s\n', fullfile(sub_path, in_name));
            summary(end+1, :) = {folder, id, 'MISSING', ''}; %#ok<AGROW>
            continue
        end
        fprintf('  %s  ->  %s\n', in_name, out_name);

        try
            % 1. load
            EEG = pop_loadset('filename', in_name, 'filepath', sub_path);

            % 2. keep the 26 channels (case-insensitive: 'PZ' = 'Pz')
            labels = {EEG.chanlocs.labels};
            keep = [];
            for c = 1:numel(CHANNELS_26)
                k = find(strcmpi(labels, CHANNELS_26{c}), 1);
                if isempty(k)
                    error('channel %s not found in the file', CHANNELS_26{c});
                end
                keep(end+1) = k; %#ok<AGROW>
            end
            EEG = pop_select(EEG, 'channel', sort(keep));   % original order, as before

            % 3. interpolation
            bad = get_bad_channels(bad_table, s, {EEG.chanlocs.labels});
            if ~isempty(bad)
                EEG = pop_interp(EEG, bad, 'spherical');
                bad_txt = strjoin({EEG.chanlocs(bad).labels}, ' ');
            else
                bad_txt = 'none';
            end
            EEG.etc.interpolated_chans = bad_txt;

            % 4. average reference
            EEG = pop_reref(EEG, []);

            % 5. clean_rawdata (ASR)
            len_before = EEG.xmax;
            EEG = pop_clean_rawdata(EEG, ASR_ARGS{:});

            % 6. save
            EEG.setname = [id part OUT_TAG];
            EEG = eeg_checkset(EEG);
            pop_saveset(EEG, 'filename', out_name, 'filepath', sub_path);

            summary(end+1, :) = {folder, id, 'OK', sprintf('interp: %s | %.1f s -> %.1f s kept', ...
                                  bad_txt, len_before, EEG.xmax)}; %#ok<AGROW>
        catch ME
            fprintf('    [ERROR] %s\n', ME.message);
            summary(end+1, :) = {folder, id, 'FAILED', ME.message}; %#ok<AGROW>
        end
        clear EEG
    end
end

%% ── SUMMARY ──────────────────────────────────────────────────────────────
fprintf('\n===== SUMMARY =====\n');
for k = 1:size(summary, 1)
    fprintf('%-14s | SBJ %-3s | %-7s | %s\n', summary{k, :});
end
fprintf('\n%d files OK, %d failed, %d missing.\n', sum(strcmp(summary(:,3),'OK')), ...
        sum(strcmp(summary(:,3),'FAILED')), sum(strcmp(summary(:,3),'MISSING')));


%% ═══════════════════════════════════════════════════════════════════════
function bad = get_bad_channels(tbl, subj, labels)
% Row of this subject in the Excel table -> channel indices to interpolate.
% Accepts numbers ("3 12", or a numeric cell), names ("T7 P3"), or none/empty.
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
            else                                    % channel names
                names = regexp(x, '[,;\s]+', 'split');
                names = names(~cellfun(@isempty, names));
                for n = 1:numel(names)
                    k = find(strcmpi(labels, names{n}), 1);
                    if isempty(k)
                        error('bad channel "%s" (Excel) not found', names{n});
                    end
                    bad(end+1) = k; %#ok<AGROW>
                end
            end
        end
        return
    end
end
