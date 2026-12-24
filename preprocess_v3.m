% =========================================================================
%  preprocess_v3.m  -  new preprocessing of the resting EEG, CI and NH,
%                      eyes closed and eyes open, SAME pipeline for both groups
%
%  Steps (identical for every child):
%   1. Start from <id>_eeg_<cond>[_CI]_ucbip_hlpfilt0145.set (script1: 500 Hz,
%      pop_eegfiltnew 0.1-45 Hz, flat pass-band up to ~44.9 Hz)
%   2. Keep the 26 scalp channels; add standard 10-05 locations if missing
%   3. No extra filter (the 0.1-45 Hz filter is already applied)
%      -> FOOOF can be fitted 1-40 Hz without touching the filter roll-off
%   4. VERY CONSERVATIVE bad-channel detection (clean_rawdata, channel
%      criteria only; no data cleaning, no ASR). Bad channels are only
%      removed here and interpolated AFTER ICA.
%   5. Average reference
%   6. ICA (extended Infomax) on a 1 Hz high-passed copy, from which only
%      extreme 1 s epochs (> +-500 uV) are left out. The weights are then
%      applied to the analysis data (step 3).
%   7. AUTOMATIC removal, same rule in both groups:
%        ICLabel: Eye, Muscle, Heart, Line noise or Channel noise >= 0.80
%        ADJUST : blink, vertical or horizontal eye movement
%      A component with a clear alpha peak is never removed automatically
%      (unless ICLabel Eye >= 0.90).
%   8. CI children only (STAGE = 'manual'): manual review that removes ONLY
%      cochlear-implant artifact components. Components with an alpha peak
%      cannot be removed; a flat spectrum alone is not a reason to remove.
%   9. Remove the components, interpolate the bad channels (spherical),
%      average reference again, save <id>_eeg_<cond>[_CI]_v3_clean.set
%
%  HOW TO RUN
%   a) STAGE = 'auto'   : all children, both groups, no questions (long run).
%                         NH children are finished at this stage.
%   b) STAGE = 'manual' : CI children only, one component at a time.
%   Try first on 1-2 children: set TEST_ONLY (see SETTINGS).
%
%  Needs EEGLAB with the plugins clean_rawdata, ICLabel, ADJUST and dipfit.
%  Logs (for the Methods section) are written to BASE_DIR\preproc_v3_logs\
% =========================================================================

clear; clc;

%% ---- SETTINGS ----------------------------------------------------------
BASE_DIR = 'C:\Users\A\Dropbox\OlaEEG\eeganalysis';
STAGE    = 'auto';          % 'auto' or 'manual'
TEST_ONLY = {};             % e.g. {'NH','closed',2; 'CI','closed',2}  ({} = all)
SKIP_DONE = true;           % skip children whose output file already exists

% Input = the files made by script1_importrawdata_filter_0145.m
% (500 Hz, pop_eegfiltnew(EEG, 0.1, 45)). No extra filtering here.
NH_IDS = [2 3 4 6 7 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 28 29 30 31 32];
% group, condition, folder, subject ids, input file name (%d = id)
SETS = {
  'NH', 'closed', 'eeg_close_eye', NH_IDS, '%d_eeg_close_ucbip_hlpfilt0145.set'
  'CI', 'closed', 'eeg_close_CI',  1:25,   '%d_eeg_close_CI_ucbip_hlpfilt0145.set'
  'NH', 'open',   'eeg_open_eye',  NH_IDS, '%d_eeg_open_ucbip_hlpfilt0145.set'
  'CI', 'open',   'eeg_open_CI',   1:25,   '%d_eeg_open_CI_ucbip_hlpfilt0145.set'
};

CHANNELS = {'Fp1','Fp2','F7','F3','Fz','F4','F8','FT7','FC3','FCz','FC4','FT8', ...
            'T7','C3','Cz','C4','T8','CP3','CPz','CP4','P3','Pz','P4','O1','Oz','O2'};

% filters
HP_HZ      = [];      % [] = input already filtered 0.1-45 Hz (script1). Set e.g. 0.5 to re-filter
LP_CUTOFF  = 47.5;    % low-pass -6 dB point
LP_TRANS   = 5;       % transition 45-50 Hz -> flat pass-band up to 45 Hz
ICA_HP_HZ  = 1;       % high-pass of the copy used only to compute ICA
ICA_EPOCH_UV = 500;   % 1 s epochs above this are left out of the ICA training

% very conservative bad channels (clean_rawdata defaults are 5 / 0.8 / 4)
FLAT_SEC      = 5;    % flat for more than 5 s
CHAN_CORR     = 0.6;  % correlation with neighbours below 0.6 (default 0.8)
LINE_NOISE_SD = 6;    % line noise above 6 SD (default 4)
MAX_BAD       = 3;    % more than 3 of 26 (> ~10%) -> "needs review" in the log

% automatic component removal
ICL_THR       = 0.80; % ICLabel probability for Muscle/Eye/Heart/Line/Channel noise
ALPHA_DB      = 3;    % alpha peak = 8-13 Hz at least 3 dB above its flanks
ALPHA_EYE_OVERRIDE = 0.90;  % an alpha-peak component is removed only if Eye >= 0.90

% manual review (CI): electrodes over / around the implant (both sides)
IMPLANT_CH    = {'FT7','T7','CP3','P3','FT8','T8','CP4','P4'};

LOG_DIR = fullfile(BASE_DIR, 'preproc_v3_logs');
if ~exist(LOG_DIR, 'dir'), mkdir(LOG_DIR); end

if ~exist('pop_loadset', 'file')
    error('EEGLAB is not on the path. Run eeglab first.');
end
for fn = {'pop_clean_rawdata', 'pop_iclabel', 'ADJUST', 'pop_runica'}
    if ~exist(fn{1}, 'file')
        error('Missing EEGLAB function/plugin: %s (install it via File > Manage EEGLAB extensions)', fn{1});
    end
end

%% ---- RUN ---------------------------------------------------------------
if strcmp(STAGE, 'auto')
    hdr = {'Group','Condition','ID','n_bad_channels','bad_channels','needs_review', ...
           'n_components','auto_ICLabel','auto_ADJUST','protected_alpha','auto_removed'};
else
    hdr = {'Group','Condition','ID','component','implant_index','alpha_peak','flat_spectrum', ...
           'ICL_brain','ICL_muscle','ICL_eye','ICL_heart','ICL_line','ICL_channel','ICL_other','decision'};
end
log_rows = cell(0, numel(hdr));
for s = 1:size(SETS, 1)
    [grp, cond, folder, ids, pat] = SETS{s, :};
    if strcmp(STAGE, 'manual') && ~strcmp(grp, 'CI'), continue; end
    for id = ids
        if ~isempty(TEST_ONLY)
            hit = false;
            for t = 1:size(TEST_ONLY, 1)
                hit = hit || (strcmp(TEST_ONLY{t,1}, grp) && strcmp(TEST_ONLY{t,2}, cond) && TEST_ONLY{t,3} == id);
            end
            if ~hit, continue; end
        end
        sub_dir = fullfile(BASE_DIR, folder, num2str(id));
        in_name = sprintf(pat, id);
        base    = strrep(in_name, '_ucbip_hlpfilt0145.set', '');
        ica_name   = [base '_v3_ica.set'];
        clean_name = [base '_v3_clean.set'];
        tag = sprintf('%s %s %d', grp, cond, id);

        try
            if strcmp(STAGE, 'auto')
                if SKIP_DONE && isfile(fullfile(sub_dir, ica_name))
                    fprintf('[skip] %s: %s exists\n', tag, ica_name); continue
                end
                if ~isfile(fullfile(sub_dir, in_name))
                    fprintf('[missing] %s: %s\n', tag, fullfile(sub_dir, in_name)); continue
                end
                fprintf('\n===== %s =====\n', tag);
                EEG = run_auto(sub_dir, in_name, CHANNELS, HP_HZ, LP_CUTOFF, LP_TRANS, ...
                               ICA_HP_HZ, ICA_EPOCH_UV, FLAT_SEC, CHAN_CORR, LINE_NOISE_SD, MAX_BAD, ...
                               ICL_THR, ALPHA_DB, ALPHA_EYE_OVERRIDE, LOG_DIR, base);
                pop_saveset(EEG, 'filename', ica_name, 'filepath', sub_dir, 'savemode', 'twofiles');
                v = EEG.etc.v3;
                log_rows(end+1, :) = {grp, cond, id, numel(v.bad_channels), strjoin(v.bad_channels, ' '), ...
                    v.needs_review, size(EEG.icaweights, 1), num2str(v.auto_iclabel), num2str(v.auto_adjust), ...
                    num2str(v.protected_alpha), num2str(v.auto_removed)}; %#ok<SAGROW>
                if strcmp(grp, 'NH')       % NH: no manual step -> finish now
                    EEGc = finalize(EEG, v.auto_removed, CHANNELS);
                    pop_saveset(EEGc, 'filename', clean_name, 'filepath', sub_dir, 'savemode', 'twofiles');
                    fprintf('[saved] %s\n', clean_name);
                end

            else   % ---------------- manual, CI only ----------------
                if SKIP_DONE && isfile(fullfile(sub_dir, clean_name))
                    fprintf('[skip] %s: %s exists\n', tag, clean_name); continue
                end
                if ~isfile(fullfile(sub_dir, ica_name))
                    fprintf('[missing] %s: run STAGE = ''auto'' first\n', tag); continue
                end
                EEG = pop_loadset('filename', ica_name, 'filepath', sub_dir);
                [manual, rows] = review_ci(EEG, tag, IMPLANT_CH, ALPHA_DB);
                for r = 1:size(rows, 1)
                    log_rows(end+1, :) = [{grp, cond, id}, rows(r, :)]; %#ok<SAGROW>
                end
                rm_comps = unique([EEG.etc.v3.auto_removed(:); manual(:)])';
                EEG.etc.v3.manual_removed = manual;
                EEGc = finalize(EEG, rm_comps, CHANNELS);
                pop_saveset(EEGc, 'filename', clean_name, 'filepath', sub_dir, 'savemode', 'twofiles');
                fprintf('[saved] %s  (auto %d + implant %d components removed)\n', clean_name, ...
                        numel(EEG.etc.v3.auto_removed), numel(manual));
            end
        catch ME
            fprintf(2, '[ERROR] %s: %s\n', tag, ME.message);
            er = repmat({''}, 1, numel(hdr));
            er(1:4) = {grp, cond, id, ['ERROR: ' ME.message]};
            log_rows(end+1, :) = er; %#ok<SAGROW>
        end
    end
end

%% ---- WRITE LOG ---------------------------------------------------------
stamp = datestr(now, 'yyyymmdd_HHMMSS');
if ~isempty(log_rows)
    T = cell2table(log_rows, 'VariableNames', hdr);
    writetable(T, fullfile(LOG_DIR, sprintf('%s_log_%s.csv', STAGE, stamp)));
    fprintf('\n[DONE] log: %s\n', fullfile(LOG_DIR, sprintf('%s_log_%s.csv', STAGE, stamp)));
end


%% ========================================================================
%  LOCAL FUNCTIONS
%% ========================================================================
function EEG = run_auto(sub_dir, in_name, CHANNELS, HP_HZ, LP_CUTOFF, LP_TRANS, ...
                        ICA_HP_HZ, ICA_EPOCH_UV, FLAT_SEC, CHAN_CORR, LINE_NOISE_SD, MAX_BAD, ...
                        ICL_THR, ALPHA_DB, ALPHA_EYE_OVERRIDE, LOG_DIR, base)
    rng(42);                                       % reproducible ICA / RANSAC
    EEG = pop_loadset('filename', in_name, 'filepath', sub_dir);
    EEG = eeg_checkset(EEG);
    if EEG.trials > 1, error('expected continuous data'); end
    if EEG.srate / 2 <= 50, error('sampling rate %g Hz too low for a 45 Hz pass-band', EEG.srate); end

    % --- 2. scalp channels, canonical labels, locations -----------------
    labs = {EEG.chanlocs.labels};
    keep = []; names = {};
    for c = 1:numel(CHANNELS)
        k = find(strcmpi(strtrim(labs), CHANNELS{c}), 1);
        if ~isempty(k), keep(end+1) = k; names{end+1} = CHANNELS{c}; end %#ok<AGROW>
    end
    if numel(keep) < 20, error('only %d of the 26 scalp channels found', numel(keep)); end
    EEG = pop_select(EEG, 'channel', keep);
    for c = 1:EEG.nbchan, EEG.chanlocs(c).labels = names{c}; end
    if isempty([EEG.chanlocs.X])
        elc = which('standard_1005.elc');
        if isempty(elc)
            d = dir(fullfile(fileparts(which('eeglab')), 'plugins', '**', 'standard_1005.elc'));
            if isempty(d), error('standard_1005.elc not found (install dipfit)'); end
            elc = fullfile(d(1).folder, d(1).name);
        end
        EEG = pop_chanedit(EEG, 'lookup', elc);
    end
    full_locs = EEG.chanlocs;

    % --- 3. analysis filter ----------------------------------------------
    if ~isempty(HP_HZ)       % only if you want to re-filter (default: no)
        EEG = pop_eegfiltnew(EEG, 'locutoff', HP_HZ);
        ord = 2 * ceil(3.3 * EEG.srate / LP_TRANS / 2);       % Hamming window
        EEG = pop_eegfiltnew(EEG, 'hicutoff', LP_CUTOFF, 'filtorder', ord);
    end

    % --- 4. very conservative bad channels -------------------------------
    EEGc = pop_clean_rawdata(EEG, 'FlatlineCriterion', FLAT_SEC, 'ChannelCriterion', CHAN_CORR, ...
        'LineNoiseCriterion', LINE_NOISE_SD, 'Highpass', 'off', 'BurstCriterion', 'off', ...
        'WindowCriterion', 'off', 'BurstRejection', 'off', 'Distance', 'Euclidian');
    bad = setdiff({EEG.chanlocs.labels}, {EEGc.chanlocs.labels}, 'stable');
    clear EEGc
    if ~isempty(bad), EEG = pop_select(EEG, 'nochannel', bad); end
    fprintf('  bad channels: %s\n', strjoin(bad, ' '));

    % --- 5. average reference --------------------------------------------
    EEG = pop_reref(EEG, []);

    % --- 6. ICA on a 1 Hz high-passed copy -------------------------------
    EEGi = pop_eegfiltnew(EEG, 'locutoff', ICA_HP_HZ);
    EEGi = eeg_regepochs(EEGi, 'recurrence', 1, 'limits', [0 1], 'rmbase', NaN);
    ext  = squeeze(max(max(abs(EEGi.data), [], 1), [], 2));
    if mean(ext > ICA_EPOCH_UV) < 0.5 && any(ext > ICA_EPOCH_UV)
        EEGi = pop_rejepoch(EEGi, find(ext > ICA_EPOCH_UV), 0);
    end
    n_ica_rej = sum(ext > ICA_EPOCH_UV);
    rk = EEG.nbchan - 1;                                   % average reference
    EEGi = pop_runica(EEGi, 'icatype', 'runica', 'extended', 1, 'interrupt', 'off', 'pca', rk);
    EEG.icaweights  = EEGi.icaweights;
    EEG.icasphere   = EEGi.icasphere;
    EEG.icachansind = EEGi.icachansind;
    EEG.icawinv     = pinv(EEG.icaweights * EEG.icasphere);
    EEG.icaact      = [];
    EEG = eeg_checkset(EEG, 'ica');
    clear EEGi

    % --- 7a. ICLabel -------------------------------------------------------
    EEG = pop_iclabel(EEG, 'default');
    P = EEG.etc.ic_classification.ICLabel.classifications;  % Brain Muscle Eye Heart Line Channel Other
    auto_icl = find(any(P(:, 2:6) >= ICL_THR, 2))';

    % --- 7b. ADJUST (eye components only), on 2 s epochs ------------------
    EEGa = eeg_regepochs(EEG, 'recurrence', 2, 'limits', [0 2], 'rmbase', NaN);
    EEGa = eeg_checkset(EEGa, 'ica');
    if isempty(EEGa.icaact), EEGa.icaact = eeg_getica(EEGa); end
    [~, horiz, vert, blink] = ADJUST(EEGa, fullfile(LOG_DIR, [base '_ADJUST_report.txt']));
    auto_adj = unique([horiz(:); vert(:); blink(:)])';
    clear EEGa

    % --- 7c. alpha protection ---------------------------------------------
    [alpha, ~] = comp_flags(EEG, ALPHA_DB);
    protected = find(alpha & P(:, 3)' < ALPHA_EYE_OVERRIDE);
    auto = setdiff(union(auto_icl, auto_adj), protected);

    EEG.etc.v3 = struct('bad_channels', {bad}, 'needs_review', numel(bad) > MAX_BAD, ...
        'full_locs', {full_locs}, 'n_ica_epochs_left_out', n_ica_rej, ...
        'auto_iclabel', auto_icl, 'auto_adjust', auto_adj, ...
        'protected_alpha', intersect(protected, union(auto_icl, auto_adj)), ...
        'auto_removed', auto, 'manual_removed', [], ...
        'settings', struct('HP', HP_HZ, 'LP_cutoff', LP_CUTOFF, 'LP_trans', LP_TRANS, ...
                           'ChannelCriterion', CHAN_CORR, 'LineNoise', LINE_NOISE_SD, ...
                           'ICL_thr', ICL_THR, 'alpha_dB', ALPHA_DB));
    fprintf('  ICA: %d comps | ICLabel %s | ADJUST %s | alpha-protected %s | removed %s\n', ...
        size(EEG.icaweights, 1), mat2str(auto_icl), mat2str(auto_adj), ...
        mat2str(EEG.etc.v3.protected_alpha), mat2str(auto));
end

% -------------------------------------------------------------------------
function [alpha, flat, f, Pc] = comp_flags(EEG, ALPHA_DB)
% alpha = clear 8-13 Hz peak (>= ALPHA_DB above the 6-7.5 / 13.5-15 Hz flanks)
% flat  = 1/f slope flatter than -0.5 in log-log, 2-40 Hz
    act = eeg_getica(EEG);
    act = reshape(act, size(act, 1), []);
    win = round(4 * EEG.srate);
    [Pc, f] = pwelch(double(act'), hann(win), round(win / 2), win, EEG.srate);
    L = 10 * log10(Pc);
    ia = f >= 8 & f <= 13;  ifl = (f >= 6 & f <= 7.5) | (f >= 13.5 & f <= 15);
    alpha = (max(L(ia, :), [], 1) - mean(L(ifl, :), 1)) >= ALPHA_DB;
    ir = f >= 2 & f <= 40;
    flat = false(1, size(Pc, 2));
    for c = 1:size(Pc, 2)
        b = polyfit(log10(f(ir)), log10(Pc(ir, c)), 1);
        flat(c) = b(1) > -0.5;
    end
end

% -------------------------------------------------------------------------
function [manual, rows] = review_ci(EEG, tag, IMPLANT_CH, ALPHA_DB)
% Shows the components not removed automatically, those most focused over the
% implant first. Only cochlear-implant artifacts may be removed.
    v = EEG.etc.v3;
    P = EEG.etc.ic_classification.ICLabel.classifications;
    [alpha, flat, f, Pc] = comp_flags(EEG, ALPHA_DB);
    act = eeg_getica(EEG); act = reshape(act, size(act, 1), []);
    locs = EEG.chanlocs(EEG.icachansind);
    isimp = ismember(lower({locs.labels}), lower(IMPLANT_CH));
    n = size(EEG.icaweights, 1);
    imp = zeros(1, n);
    for c = 1:n
        w = EEG.icawinv(:, c) .^ 2;  imp(c) = sum(w(isimp)) / sum(w);
    end
    todo = setdiff(1:n, v.auto_removed);
    [~, o] = sort(imp(todo), 'descend');  todo = todo(o);
    manual = []; rows = {};
    L10 = min(size(act, 2), round(10 * EEG.srate));             % 10 s from the middle
    seg = (1:L10) + max(0, round(size(act, 2) / 2) - round(L10 / 2));
    seg = seg(seg <= size(act, 2));
    fprintf('\n===== %s : %d components to review (auto-removed: %s) =====\n', tag, numel(todo), mat2str(v.auto_removed));
    fprintf('Remove ONLY cochlear-implant artifacts (focal over the implant side,\n');
    fprintf('non-physiological time course). Flat spectrum alone is NOT a reason.\n');
    done = false;
    for c = todo
        dec = 'keep';
        if ~done
            hf = figure('Name', sprintf('%s  IC %d', tag, c), 'Color', 'w', 'Position', [100 100 1200 420]);
            subplot(1, 3, 1); topoplot(EEG.icawinv(:, c), locs, 'electrodes', 'labels');
            title(sprintf('IC %d   implant index %.2f', c, imp(c)));
            subplot(1, 3, 2); semilogy(f, Pc(:, c)); xlim([1 45]); grid on; xlabel('Hz');
            title(sprintf('alpha peak: %s   flat: %s', yn(alpha(c)), yn(flat(c))));
            subplot(1, 3, 3); plot((0:numel(seg) - 1) / EEG.srate, act(c, seg)); xlabel('s'); axis tight;
            title(sprintf('Brain %.2f Mus %.2f Eye %.2f Line %.2f Chan %.2f Oth %.2f', ...
                  P(c, 1), P(c, 2), P(c, 3), P(c, 5), P(c, 6), P(c, 7)), 'FontSize', 8);
            drawnow;
            r = lower(strtrim(input(sprintf('IC %d: r = remove (implant artifact) | k = keep | q = keep all remaining: ', c), 's')));
            if strcmp(r, 'r')
                if alpha(c)
                    fprintf('   IC %d has an alpha peak -> kept (protocol)\n', c); dec = 'keep (alpha protected)';
                else
                    manual(end+1) = c; dec = 'remove: implant artifact'; %#ok<AGROW>
                end
            elseif strcmp(r, 'q')
                done = true; dec = 'keep (not reviewed)';
            end
            close(hf);
        else
            dec = 'keep (not reviewed)';
        end
        rows(end+1, :) = {c, round(imp(c), 3), alpha(c), flat(c), ...
            P(c, 1), P(c, 2), P(c, 3), P(c, 4), P(c, 5), P(c, 6), P(c, 7), dec}; %#ok<AGROW>
    end
end

function s = yn(b), if b, s = 'YES'; else, s = 'no'; end, end

% -------------------------------------------------------------------------
function EEG = finalize(EEG, rm_comps, ~)
% remove components, interpolate bad channels, average reference, fixed order
    if ~isempty(rm_comps), EEG = pop_subcomp(EEG, rm_comps, 0); end
    full_locs = EEG.etc.v3.full_locs;
    EEG.icaact = []; EEG.icawinv = []; EEG.icasphere = []; EEG.icaweights = []; EEG.icachansind = [];
    if EEG.nbchan < numel(full_locs)
        EEG = pop_interp(EEG, full_locs, 'spherical');
    end
    EEG = pop_reref(EEG, []);
    EEG.etc.v3.removed_components = rm_comps;
    EEG = eeg_checkset(EEG);
end
