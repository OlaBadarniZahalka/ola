% =========================================================================
%  script3_manual_AR_prep_ICA_0145.m
%  Script #3 (new version): amplitude threshold + MANUAL cleaning before ICA
%
%  Same steps as your old Script3_Manual_AR_Prep_ICA, on the files from
%  script 2:
%      1. load    <id><cond>_ucbip_hlpfilt0145_CH26_interp_reref_ASR.set
%      2. delete segments over +-200 uV (ERPLAB pop_continuousartdet,
%         window 100 ms, step 100 ms, as before)
%      3. the data opens in a scroll window: mark bad segments with the
%         mouse, then press REJECT (or just close the window if nothing
%         needs to be removed). The script waits until you are done.
%      4. save    <id><cond>_ucbip_hlpfilt0145_ICA-Prep2.set
%
%  You can stop at any time: subjects that already have an ICA-Prep2 file
%  are skipped, so the next run continues where you stopped.
%  Run it with F5 / Run (not by selecting lines).
% =========================================================================

close all; clearvars; clc;

%% ── SETTINGS ────────────────────────────────────────────────────────────
CODE_DIR = fileparts(mfilename('fullpath'));
BASE_DIR = fileparts(CODE_DIR);

IN_TAG  = '_ucbip_hlpfilt0145_CH26_interp_reref_ASR';
OUT_TAG = '_ucbip_hlpfilt0145_ICA-Prep2';

% Which datasets to do now (1 = open NH, 2 = open CI, 3 = close NH, 4 = close CI)
DO_DATASETS = 1:4;

DATASETS = {
    'eeg_open_eye',  '_eeg_open',     'NH';
    'eeg_open_CI',   '_eeg_open_CI',  'CI';
    'eeg_close_eye', '_eeg_close',    'NH';
    'eeg_close_CI',  '_eeg_close_CI', 'CI';
};

SUBJECTS.NH = [2 3 4 6 7 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 28 29 30 31 32];
SUBJECTS.CI = 1:25;

AMP_TH   = [-200 200];   % uV
WIN_MS   = 100;
STEP_MS  = 100;
VIEW_SEC = 10;           % seconds shown per page in the scroll window

%% ── EEGLAB ───────────────────────────────────────────────────────────────
if ~exist('pop_loadset', 'file')
    error('EEGLAB is not on the path. Run: addpath(''<eeglab folder>''); eeglab nogui');
end
eeglab nogui;
if ~exist('pop_continuousartdet', 'file')
    error('ERPLAB is needed for pop_continuousartdet.');
end
fprintf('\nData folder: %s\n', BASE_DIR);

%% ── LOOP ─────────────────────────────────────────────────────────────────
for d = DO_DATASETS
    [folder, part, group] = DATASETS{d, :};
    fprintf('\n===== %s =====\n', folder);

    for s = SUBJECTS.(group)
        id       = num2str(s);
        sub_path = fullfile(BASE_DIR, folder, id);
        in_name  = [id part IN_TAG '.set'];
        out_name = [id part OUT_TAG '.set'];

        if isfile(fullfile(sub_path, out_name))
            fprintf('  [DONE already] %s\n', out_name);
            continue
        end
        if ~isfile(fullfile(sub_path, in_name))
            fprintf('  [SKIP] not found: %s\n', fullfile(sub_path, in_name));
            continue
        end

        % 1. load
        EEG = pop_loadset('filename', in_name, 'filepath', sub_path);
        len0 = EEG.xmax;

        % 2. +-200 uV threshold (same as before)
        EEG = pop_continuousartdet(EEG, 'ampth', AMP_TH, 'winms', WIN_MS, ...
                  'stepms', STEP_MS, 'chanArray', 1:EEG.nbchan, 'review', 'off');
        len1 = EEG.xmax;

        % 3. manual cleaning: the script waits until the window is closed
        clear TMPREJ_DONE
        title_txt = sprintf('%s  SBJ %s  -  mark bad segments, then REJECT (or close if none)', folder, id);
        eegplot(EEG.data, 'srate', EEG.srate, 'eloc_file', EEG.chanlocs, ...
                'events', EEG.event, 'winlength', VIEW_SEC, 'title', title_txt, ...
                'butlabel', 'REJECT', 'command', 'TMPREJ_DONE = TMPREJ;');
        uiwait(gcf);

        if exist('TMPREJ_DONE', 'var') && ~isempty(TMPREJ_DONE)
            regions = round(TMPREJ_DONE(:, 1:2));       % [start end] in samples
            EEG = eeg_eegrej(EEG, regions);
            n_manual = size(regions, 1);
        else
            n_manual = 0;
        end

        % 4. save
        EEG.setname = [id part OUT_TAG];
        EEG = eeg_checkset(EEG);
        pop_saveset(EEG, 'filename', out_name, 'filepath', sub_path);

        fprintf('  SBJ %s: %.1f s -> %.1f s after +-200 uV -> %.1f s after manual (%d segments)\n', ...
                id, len0, len1, EEG.xmax, n_manual);
        clear EEG
    end
end
fprintf('\nDONE\n');
