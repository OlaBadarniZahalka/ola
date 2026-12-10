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
BASE_DIR = 'C:\Users\olaba\Dropbox\OlaEEG\eeganalysis';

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

ELP_FILE  = 'C:\Users\olaba\Documents\MATLAB\ola eeg\eeglab_current\eeglab2023.0\plugins\dipfit\standard_BESA\standard-10-5-cap385.elp';
LOCS_FILE = 'C:\Users\olaba\Documents\MATLAB\ola eeg\VP\VP_block1\Standard-10-20-Cap32new.locs';

FILT_TAG  = sprintf('_ucbip_hlpfilt%02d%02d', round(HP_CUTOFF*10), LP_CUTOFF);  % '_ucbip_hlpfilt0145'

%% ── EEGLAB (once, without GUI) ───────────────────────────────────────────
if ~exist('pop_loadset', 'file')
    error('EEGLAB is not on the path. Run: addpath(''<eeglab folder>''); eeglab nogui');
end
eeglab nogui;

%% ── LOOP ─────────────────────────────────────────────────────────────────
summary = {};   % summary: one line per file

for d = 1:size(DATASETS, 1)
    folder   = DATASETS{d, 1};
    raw_suf  = DATASETS{d, 2};
    out_part = DATASETS{d, 3};
    group    = DATASETS{d, 4};
    fprintf('\n===== %s =====\n', folder);

    for s = SUBJECTS.(group)
        id       = num2str(s);
        sub_path = fullfile(BASE_DIR, folder, id);
        raw_name = [id raw_suf];

        if ~isfile(fullfile(sub_path, raw_name))
            fprintf('  [SKIP] not found: %s\n', fullfile(sub_path, raw_name));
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
            EEG = pop_chanedit(EEG, 'lookup', ELP_FILE, ...
                                    'load', {LOCS_FILE, 'filetype', 'autodetect'});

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
