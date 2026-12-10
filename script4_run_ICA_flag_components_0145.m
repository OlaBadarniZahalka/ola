% =========================================================================
%  script4_run_ICA_flag_components_0145.m
%  Script #4 (new version): ICA + automatic PROPOSAL of components to remove
%
%  Same idea as your old Script4_Run_ICA + Script4_View_ICA_Components,
%  for all 4 datasets in one go:
%      1. load the cleaned file (ICA-Prep2 from script 3, or the ASR file
%         from script 2 if you skip the manual cleaning: see INPUT_TAG)
%      2. ICA: runica extended, as before, but with PCA to the data rank
%         (the interpolation + average reference make the 26 channels
%         rank-deficient; without this the ICA can give "ghost" components)
%      3. ICLabel (as before)
%      4. ADJUST (if installed): blinks, eye movements, generic discontinuities
%      5. focal + flat-spectrum rule, the same for NH and CI: one component
%         carried by 1-2 electrodes with no 1/f spectrum = implant /
%         electrode artifact
%      6. saves  <id><cond>_ucbip_hlpfilt0145_ICA-Weighted.set
%         a figure of all components (proposed ones in red) in <subject>\Graphs
%         and the proposed list in  ICA_Components_0145_proposed.xlsx
%         (one sheet per dataset: open_NH, open_CI, close_NH, close_CI)
%
%  Then: look at the figures. If you change anything, save the Excel as
%  ICA_Components_0145_final.xlsx (so a new run of this script does not
%  overwrite your corrections) and run script 5, which removes the listed
%  components.
%  Subjects that already have an ICA-Weighted file are skipped (ICA is not
%  recomputed: it is slightly different every run).
% =========================================================================

close all; clearvars; clc;

%% ── SETTINGS ────────────────────────────────────────────────────────────
CODE_DIR = fileparts(mfilename('fullpath'));
BASE_DIR = fileparts(CODE_DIR);

INPUT_TAG = '_ucbip_hlpfilt0145_ICA-Prep2';                    % after script 3
% INPUT_TAG = '_ucbip_hlpfilt0145_CH26_interp_reref_ASR';      % if no manual cleaning
OUT_TAG   = '_ucbip_hlpfilt0145_ICA-Weighted';
XLS_OUT   = fullfile(CODE_DIR, 'ICA_Components_0145_proposed.xlsx');   % rewritten each run

DATASETS = {
    'eeg_open_eye',  '_eeg_open',     'NH', 'open_NH';
    'eeg_open_CI',   '_eeg_open_CI',  'CI', 'open_CI';
    'eeg_close_eye', '_eeg_close',    'NH', 'close_NH';
    'eeg_close_CI',  '_eeg_close_CI', 'CI', 'close_CI';
};
DO_DATASETS = 1:4;

SUBJECTS.NH = [2 3 4 6 7 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 28 29 30 31 32];
SUBJECTS.CI = 1:25;

% ICLabel: propose a component when its probability is >= threshold
% classes: 1 Brain 2 Muscle 3 Eye 4 Heart 5 Line Noise 6 Channel Noise 7 Other
ICL_THRESH = struct('Muscle', 0.8, 'Eye', 0.8, 'Heart', 0.8, 'Line_Noise', 0.8, 'Channel_Noise', 0.8);

USE_ADJUST = true;          % ADJUST needs epochs: 2-s pseudo-epochs are made only for it

% focal + flat rule (implant / electrode artifact)
FOCAL_MIN = 0.5;            % >= 50% of the component's map power on its top electrode
FLAT_MAX  = -0.5;           % log-log spectral slope 2-40 Hz above -0.5 (EEG is about -1 to -2)

%% ── EEGLAB ───────────────────────────────────────────────────────────────
if ~exist('pop_loadset', 'file')
    error('EEGLAB is not on the path. Run: addpath(''<eeglab folder>''); eeglab nogui');
end
eeglab nogui;
if ~exist('pop_iclabel', 'file'), error('ICLabel plugin not found.'); end
if USE_ADJUST && ~exist('ADJUST', 'file')
    warning('ADJUST not found: continuing with ICLabel + focal rule only.');
    USE_ADJUST = false;
end
fprintf('\nData folder: %s\n', BASE_DIR);

%% ── LOOP ─────────────────────────────────────────────────────────────────
for d = DO_DATASETS
    [folder, part, group, sheet] = DATASETS{d, :};
    fprintf('\n===== %s =====\n', folder);
    rows = {'Subject', 'Components', 'Reasons', 'N_ICs'};

    for s = SUBJECTS.(group)
        id       = num2str(s);
        sub_path = fullfile(BASE_DIR, folder, id);
        in_name  = [id part INPUT_TAG '.set'];
        out_name = [id part OUT_TAG '.set'];

        try
            if isfile(fullfile(sub_path, out_name))
                fprintf('  [ICA exists, not recomputed] %s\n', out_name);
                EEG = pop_loadset('filename', out_name, 'filepath', sub_path);
            elseif isfile(fullfile(sub_path, in_name))
                fprintf('  %s  ->  %s\n', in_name, out_name);
                EEG = pop_loadset('filename', in_name, 'filepath', sub_path);
                % 2. ICA with PCA to the data rank
                rnk = rank(double(EEG.data));
                fprintf('    rank %d of %d channels\n', rnk, EEG.nbchan);
                EEG = pop_runica(EEG, 'icatype', 'runica', 'extended', 1, ...
                                 'pca', rnk, 'interrupt', 'off');
            else
                fprintf('  [SKIP] not found: %s\n', fullfile(sub_path, in_name));
                continue
            end
            EEG = eeg_checkset(EEG, 'ica');
            ncomp = size(EEG.icaweights, 1);
            EEG.icaact = (EEG.icaweights * EEG.icasphere) * double(EEG.data(EEG.icachansind, :));

            % 3. ICLabel
            EEG = pop_iclabel(EEG, 'default');
            P = EEG.etc.ic_classification.ICLabel.classifications;   % ncomp x 7
            cls = {'Brain','Muscle','Eye','Heart','Line_Noise','Channel_Noise','Other'};
            reason = repmat({''}, 1, ncomp);
            for c = 2:6
                th = ICL_THRESH.(cls{c});
                for k = find(P(:, c) >= th)'
                    reason{k} = add_reason(reason{k}, sprintf('%s %.2f', cls{c}, P(k, c)));
                end
            end

            % 4. ADJUST on 2-s pseudo-epochs
            if USE_ADJUST
                try
                    EP = eeg_regepochs(EEG, 'recurrence', 2, 'limits', [0 2], 'rmbase', NaN);
                    EP.icaact = reshape((EP.icaweights * EP.icasphere) * ...
                        reshape(double(EP.data(EP.icachansind, :, :)), numel(EP.icachansind), []), ...
                        ncomp, EP.pnts, EP.trials);
                    adj_report = fullfile(sub_path, [id part '_ADJUST_report_0145.txt']);
                    [~, horiz, vert, blink, disc] = ADJUST(EP, adj_report);
                    for k = blink, reason{k} = add_reason(reason{k}, 'ADJUST blink'); end
                    for k = vert,  reason{k} = add_reason(reason{k}, 'ADJUST vert. eye'); end
                    for k = horiz, reason{k} = add_reason(reason{k}, 'ADJUST horiz. eye'); end
                    for k = disc,  reason{k} = add_reason(reason{k}, 'ADJUST discontinuity'); end
                    close all
                catch MEa
                    fprintf('    [ADJUST failed] %s\n', MEa.message);
                end
            end

            % 5. focal + flat spectrum
            [focal, slope] = focal_flat(EEG);
            for k = find(focal >= FOCAL_MIN & slope > FLAT_MAX)
                reason{k} = add_reason(reason{k}, sprintf('focal %.0f%% flat slope %.2f', 100*focal(k), slope(k)));
            end

            proposed = find(~cellfun(@isempty, reason));
            EEG.etc.ic_proposed = proposed;
            EEG.etc.ic_proposed_reason = reason;

            % 6. save set + figure + row for Excel
            if ~isfile(fullfile(sub_path, out_name))
                EEG.setname = [id part OUT_TAG];
                EEG2 = EEG; EEG2.icaact = [];          % keep the file small
                pop_saveset(EEG2, 'filename', out_name, 'filepath', sub_path);
                clear EEG2
            end
            save_component_figure(EEG, P, cls, reason, ...
                fullfile(sub_path, 'Graphs'), [id part '_ICA_components_0145.png'], ...
                sprintf('%s SBJ %s', folder, id));

            why = strjoin(arrayfun(@(k) sprintf('IC%d: %s', k, reason{k}), proposed, 'UniformOutput', false), ' | ');
            rows(end+1, :) = {s, num2str(proposed), why, ncomp}; %#ok<AGROW>
            fprintf('    proposed: [%s]\n', num2str(proposed));
        catch ME
            fprintf('    [ERROR] %s\n', ME.message);
            rows(end+1, :) = {s, 'ERROR', ME.message, NaN}; %#ok<AGROW>
        end
        clear EEG EP
    end

    try
        writecell(rows, XLS_OUT, 'Sheet', sheet);
    catch MEx
        fprintf('[WARN] could not write %s (close it in Excel?): %s\n', XLS_OUT, MEx.message);
    end
end
fprintf('\nDONE. Check the figures in each subject''s Graphs folder and the Excel:\n  %s\n', XLS_OUT);


%% ═══════════════════════════════════════════════════════════════════════
function r = add_reason(r, txt)
    if isempty(r), r = txt; else, r = [r '; ' txt]; end
end

% -------------------------------------------------------------------------
function [focal, slope] = focal_flat(EEG)
% focal: share of the scalp map power on the top electrode
% slope: log-log slope of the component spectrum between 2 and 40 Hz
%        (own Welch: no Signal Processing Toolbox needed)
    W = EEG.icawinv;
    focal = max(W.^2, [], 1) ./ sum(W.^2, 1);

    act  = EEG.icaact;
    act  = reshape(act, size(act, 1), []);
    nwin = 2 * EEG.srate;
    win  = 0.5 - 0.5*cos(2*pi*(0:nwin-1)'/(nwin-1));
    step = nwin/2;
    nseg = floor((size(act, 2) - nwin)/step) + 1;
    f    = (0:nwin/2) * EEG.srate / nwin;
    sel  = f >= 2 & f <= 40;
    slope = zeros(1, size(act, 1));
    for c = 1:size(act, 1)
        pxx = zeros(nwin/2 + 1, 1);
        for g = 1:nseg
            seg = act(c, (g-1)*step + (1:nwin))';
            X   = fft((seg - mean(seg)) .* win);
            pxx = pxx + abs(X(1:nwin/2 + 1)).^2;
        end
        b = polyfit(log10(f(sel)), log10(pxx(sel)' + eps), 1);
        slope(c) = b(1);
    end
end

% -------------------------------------------------------------------------
function save_component_figure(EEG, P, cls, reason, out_dir, out_file, ttl)
    if ~isfolder(out_dir), mkdir(out_dir); end
    ncomp = size(EEG.icawinv, 2);
    ncol  = 6;
    nrow  = ceil(ncomp / ncol);
    fig = figure('Visible', 'off', 'Position', [50 50 1500 260*nrow]);
    for k = 1:ncomp
        subplot(nrow, ncol, k);
        topoplot(EEG.icawinv(:, k), EEG.chanlocs(EEG.icachansind), 'electrodes', 'off');
        [p, c] = max(P(k, :));
        t = sprintf('IC%d %s %.2f', k, cls{c}, p);
        if ~isempty(reason{k})
            title({t, 'REMOVE?'}, 'Color', 'r', 'FontSize', 8, 'Interpreter', 'none');
        else
            title(t, 'FontSize', 8, 'Interpreter', 'none');
        end
    end
    sgtitle(ttl, 'Interpreter', 'none');
    saveas(fig, fullfile(out_dir, out_file));
    close(fig);
end
