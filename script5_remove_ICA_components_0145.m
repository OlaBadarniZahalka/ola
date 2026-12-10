% =========================================================================
%  script5_remove_ICA_components_0145.m
%  Script #5 (new version): remove the ICA components listed in the Excel
%
%  Same as your old Script5_Remove_ICA_Components, for all 4 datasets:
%      1. load    <id><cond>_ucbip_hlpfilt0145_ICA-Weighted.set   (script 4)
%      2. read the components of this subject from the Excel:
%            ICA_Components_0145_final.xlsx     (your corrected version) or,
%            if it does not exist, ICA_Components_0145_proposed.xlsx
%         sheets open_NH, open_CI, close_NH, close_CI;
%         column "Components" = e.g. "1 4 9" (empty = remove nothing)
%      3. remove them (pop_subcomp)
%      4. save    <id><cond>_ucbip_hlpfilt0145_ICA_Corr.set   -> input for FOOOF
% =========================================================================

close all; clearvars; clc;

%% ── SETTINGS ────────────────────────────────────────────────────────────
CODE_DIR = fileparts(mfilename('fullpath'));
BASE_DIR = fileparts(CODE_DIR);

IN_TAG  = '_ucbip_hlpfilt0145_ICA-Weighted';
OUT_TAG = '_ucbip_hlpfilt0145_ICA_Corr';

XLS_FINAL    = fullfile(CODE_DIR, 'ICA_Components_0145_final.xlsx');
XLS_PROPOSED = fullfile(CODE_DIR, 'ICA_Components_0145_proposed.xlsx');

DATASETS = {
    'eeg_open_eye',  '_eeg_open',     'NH', 'open_NH';
    'eeg_open_CI',   '_eeg_open_CI',  'CI', 'open_CI';
    'eeg_close_eye', '_eeg_close',    'NH', 'close_NH';
    'eeg_close_CI',  '_eeg_close_CI', 'CI', 'close_CI';
};
DO_DATASETS = 1:4;

SUBJECTS.NH = [2 3 4 6 7 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 28 29 30 31 32];
SUBJECTS.CI = 1:25;

%% ── EEGLAB ───────────────────────────────────────────────────────────────
if ~exist('pop_loadset', 'file')
    error('EEGLAB is not on the path. Run: addpath(''<eeglab folder>''); eeglab nogui');
end
eeglab nogui;

if isfile(XLS_FINAL)
    XLS = XLS_FINAL;
elseif isfile(XLS_PROPOSED)
    XLS = XLS_PROPOSED;
    fprintf('\n[NOTE] %s not found: using the PROPOSED components.\n', XLS_FINAL);
else
    error('No component Excel found. Run script 4 first.');
end
fprintf('\nComponents from: %s\n', XLS);

%% ── LOOP ─────────────────────────────────────────────────────────────────
summary = {};
for d = DO_DATASETS
    [folder, part, group, sheet] = DATASETS{d, :};
    fprintf('\n===== %s =====\n', folder);
    tbl = readcell(XLS, 'Sheet', sheet);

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

        try
            comps = components_of(tbl, s);
            EEG = pop_loadset('filename', in_name, 'filepath', sub_path);
            ncomp = size(EEG.icaweights, 1);
            if any(comps < 1 | comps > ncomp)
                error('component number out of range 1-%d: [%s]', ncomp, num2str(comps));
            end
            if ~isempty(comps)
                EEG = pop_subcomp(EEG, comps, 0);
            end
            EEG.etc.removed_ICs = comps;
            EEG.setname = [id part OUT_TAG];
            EEG = eeg_checkset(EEG);
            pop_saveset(EEG, 'filename', out_name, 'filepath', sub_path);
            fprintf('  SBJ %s: removed %d of %d ICs [%s]\n', id, numel(comps), ncomp, num2str(comps));
            summary(end+1, :) = {folder, id, 'OK', sprintf('%d/%d ICs removed [%s]', numel(comps), ncomp, num2str(comps))}; %#ok<AGROW>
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


%% ═══════════════════════════════════════════════════════════════════════
function comps = components_of(tbl, subj)
% Finds the row of this subject (column 1) and reads column 2
% ("1 4 9", a single number, or empty).
    comps = [];
    found = false;
    for r = 2:size(tbl, 1)                       % row 1 = header
        v = tbl{r, 1};
        if ischar(v) || isstring(v), v = str2double(v); end
        if isnumeric(v) && ~isempty(v) && v == subj
            found = true;
            x = tbl{r, 2};
            if isnumeric(x)
                if ~any(isnan(x)), comps = x(:)'; end
            elseif ischar(x) || isstring(x)
                if strcmpi(strtrim(char(x)), 'ERROR')
                    error('script 4 failed for this subject');
                end
                comps = str2num(char(x)); %#ok<ST2NM>
            end
            break
        end
    end
    if ~found
        error('subject %d not in the Excel sheet', subj);
    end
    comps = unique(round(comps(:)'));
end
