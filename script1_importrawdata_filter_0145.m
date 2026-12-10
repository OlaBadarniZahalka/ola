% =========================================================================
%  script1_importrawdata_filter_0145.m
%  Script #1 (new version): import raw resting EEG and filter 0.1-45 Hz
%
%  Same steps as the old script1_importrawdata_filter_eeg_open(_CI).m,
%  but with a 45 Hz low-pass instead of 30 Hz, so the whole beta band
%  (13-30 Hz) is kept for FOOOF. Runs all 4 datasets in one go:
%      NH eyes open    eeg_open_eye\<id>\<id>_eeg_open.set
%      CI eyes open    eeg_open_CI\<id>\<id>_eeg_open_CI.set
%      NH eyes closed  eeg_close_eye\<id>\<id>_eeg_close.set
%      CI eyes closed  eeg_close_CI\<id>\<id>_eeg_close_CI.set
%
%  Subjects: NH = 2-32 without 5, 8, 14, 27 (27 subjects), CI = 1-25.
%
%  Steps per subject:
%      1. load raw .set
%      2. resample to 500 Hz
%      3. channel locations (32-channel 10-20 cap)
%      4. band-pass 0.1-45 Hz (pop_eegfiltnew, same call as before)
%      5. save  <id>_eeg_<cond>[_CI]_ucbip_hlpfilt0145.set
%
%  The old 0130 files are NOT overwritten (the new files are named 0145).
%  Manual cleaning + ICA are done in the next script, as before.
% =========================================================================

close all; clearvars; clc;

%% ── SETTINGS ────────────────────────────────────────────────────────────
% Data folder = the folder ABOVE the folder of this script
% (script in ...\eeganalysis\MatlabCodes  ->  data in ...\eeganalysis).
% Works on any computer (C:\Users\olaba\... or C:\Users\A\...).
BASE_DIR = fileparts(fileparts(mfilename('fullpath')));
% BASE_DIR = 'C:\Users\A\Dropbox\OlaEEG\eeganalysis';   % or set it by hand

% folder, raw-file suffix, output tag
DATASETS = {
%   folder           raw file  = <id><suffix>    output name part   group
    'eeg_open_eye',  '_eeg_open.set',            '_eeg_open',         'NH';
    'eeg_open_CI',   '_eeg_open_CI.set',         '_eeg_open_CI',      'CI';
    'eeg_close_eye', '_eeg_close.set',           '_eeg_close',        'NH';
    'eeg_close_CI',  '_eeg_close_CI.set',        '_eeg_close_CI',     'CI';
};

% Subjects per group (NH 1, 5, 8, 14 and 27 are not included)
SUBJECTS.NH = [2 3 4 6 7 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 28 29 30 31 32];
SUBJECTS.CI = 1:25;

NEW_SRATE = 500;          % Hz (as before)
HP_CUTOFF = 0.1;          % Hz (as before)
LP_CUTOFF = 45;           % Hz (was 30). 45 leaves a margin above the
                          % FOOOF fit range (up to 40 Hz) and stays below 50 Hz.
                          % Change to 40 here if you prefer.

% Channel locations. The 32-channel .locs file you used before; put a copy
% next to this script (MatlabCodes) or write its full path here.
LOCS_FILE = 'Standard-10-20-Cap32new.locs';

FILT_TAG  = sprintf('_ucbip_hlpfilt%02d%02d', round(HP_CUTOFF*10), LP_CUTOFF);  % '_ucbip_hlpfilt0145'

%% ── EEGLAB (once, without GUI) ───────────────────────────────────────────
if ~exist('pop_loadset', 'file')
    error('EEGLAB is not on the path. Run: addpath(''<eeglab folder>''); eeglab nogui');
end
eeglab nogui;

fprintf('\nData folder: %s\n', BASE_DIR);
if ~isfolder(BASE_DIR)
    error('Data folder not found: %s', BASE_DIR);
end

% standard 10-5 template that comes with EEGLAB (dipfit plugin)
ELP_FILE = fullfile(fileparts(which('eeglab')), 'plugins', 'dipfit', 'standard_BESA', 'standard-10-5-cap385.elp');
if ~isfile(ELP_FILE)
    hits = dir(fullfile(fileparts(which('eeglab')), 'plugins', 'dipfit*', 'standard_BESA', 'standard-10-5-cap385.elp'));
    if ~isempty(hits), ELP_FILE = fullfile(hits(1).folder, hits(1).name); end
end

% find the .locs file: as given, next to this script, or anywhere under BASE_DIR
if ~isfile(LOCS_FILE)
    [~, nm, ex] = fileparts(LOCS_FILE);
    cand = fullfile(fileparts(mfilename('fullpath')), [nm ex]);
    if isfile(cand)
        LOCS_FILE = cand;
    else
        hits = dir(fullfile(BASE_DIR, '**', [nm ex]));
        if ~isempty(hits)
            LOCS_FILE = fullfile(hits(1).folder, hits(1).name);
        else
            LOCS_FILE = '';
        end
    end
end
if isempty(LOCS_FILE)
    fprintf('[WARN] Standard-10-20-Cap32new.locs not found: locations taken from the 10-5 template by channel label.\n');
else
    fprintf('Channel locations: %s\n', LOCS_FILE);
end

%% ── LOOP ─────────────────────────────────────────────────────────────────
summary = {};   % summary: one line per file

for d = 1:size(DATASETS, 1)
    folder   = DATASETS{d, 1};
    raw_suf  = DATASETS{d, 2};
    out_part = DATASETS{d, 3};
    group    = DATASETS{d, 4};
    fprintf('\n===== %s =====\n', folder);
    shown_listing = false;   % show the folder contents once if a file is missing

    for s = SUBJECTS.(group)
        id       = num2str(s);
        sub_path = fullfile(BASE_DIR, folder, id);
        raw_name = [id raw_suf];

        if ~isfile(fullfile(sub_path, raw_name))
            fprintf('  [SKIP] not found: %s\n', fullfile(sub_path, raw_name));
            if ~shown_listing
                if ~isfolder(sub_path)
                    fprintf('         (folder does not exist: %s)\n', sub_path);
                else
                    f = dir(fullfile(sub_path, '*.set'));
                    fprintf('         .set files in this folder:\n');
                    fprintf('           %s\n', f.name);
                end
                shown_listing = true;
            end
            summary(end+1, :) = {folder, id, 'MISSING', fullfile(sub_path, raw_name)}; %#ok<AGROW>
            continue
        end

        out_name = [id out_part FILT_TAG '.set'];
        fprintf('  %s  ->  %s\n', raw_name, out_name);

        try
            % 1. load
            EEG = pop_loadset('filename', raw_name, 'filepath', sub_path);
            orig_srate = EEG.srate;

            % 2. resample
            if EEG.srate ~= NEW_SRATE
                EEG = pop_resample(EEG, NEW_SRATE);
            end

            % 3. channel locations
            if isempty(LOCS_FILE)
                EEG = pop_chanedit(EEG, 'lookup', ELP_FILE);
            else
                EEG = pop_chanedit(EEG, 'lookup', ELP_FILE, ...
                                        'load', {LOCS_FILE, 'filetype', 'autodetect'});
            end

            % 4. band-pass filter
            EEG = pop_eegfiltnew(EEG, HP_CUTOFF, LP_CUTOFF);

            % 5. save
            EEG.setname = [id out_part FILT_TAG];
            EEG = eeg_checkset(EEG);
            pop_saveset(EEG, 'filename', out_name, 'filepath', sub_path);

            summary(end+1, :) = {folder, id, 'OK', ...
                sprintf('%d ch | %.1f s | %g -> %g Hz', EEG.nbchan, EEG.xmax, orig_srate, EEG.srate)}; %#ok<AGROW>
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
    fprintf('%-14s | SBJ %-3s | %-6s | %s\n', summary{k, :});
end
fprintf('\n%d files OK, %d failed, %d missing.\n', sum(strcmp(summary(:,3),'OK')), ...
        sum(strcmp(summary(:,3),'FAILED')), sum(strcmp(summary(:,3),'MISSING')));
