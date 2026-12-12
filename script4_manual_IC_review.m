% =========================================================================
%  script4_manual_IC_review.m
%  Manual check of the ICs that are LEFT after the automatic cleaning
%  (script 3, ADJUST_MODE = 'eye': adjusted-ADJUST eye ICs + ICLabel Eye/Muscle
%  >= 0.8), for the subjects in REVIEW: all CI files (implant artifact; the
%  processor was on during the recording).
%  The implant side is read from CI_implant_side.csv (subject,side with
%  side R, L or B) and the electrodes over the implant are marked in red.
%
%  For each subject it shows:
%    Figure 1: scalp map of every remaining IC, with its ICLabel class
%    Figure 2: spectrum of every remaining IC (1-45 Hz, dB)
%  and you type what to do. Decisions are saved to manual_IC_decisions.csv
%  (folder, subject, ICs, their ICLabel class, your reason, date).
%  At the end it asks "Apply the decisions now?": y runs script 3 for these
%  subjects only and writes new files ..._ADJeye_ICL_MAN.set (the automatic
%  _ADJeye_ICL files stay, for the sensitivity analysis).
%
%  Criteria (write them in the methods; decide on the IC, not on the slope):
%   Muscle (Chaumon et al., 2015; ICLabel tutorial):
%     map: small focal spot at the edge (temporal / frontal-lateral);
%     spectrum: rises or stays flat above ~20 Hz; time course: bursts
%   Implant (Viola et al., 2012, spatial part only, no stimulus here):
%     map: focal around the implant side (T7/T8, FT7/FT8, TP side);
%     spectrum: narrow peaks or flat plateau
%   Keep (brain): dipolar or broad map, 1/f spectrum with alpha/theta peak
%
%  Input : <id><part>_ucbip_hlpfilt0145.set        (from script 1)
%          <id><part>_MADE_ICA.mat                 (from script 2)
%          <id><part>_ucbip_hlpfilt0145_ADJeye_ICL.set (script 3, ICs already removed)
%          CI_implant_side.csv (in MatlabCodes)
% =========================================================================

clear; clc;

%% ── SETTINGS ────────────────────────────────────────────────────────────
CODE_DIR = fileparts(mfilename('fullpath'));
BASE_DIR = fileparts(CODE_DIR);
if ~isfolder(fullfile(BASE_DIR, 'eeg_open_eye'))
    CODE_DIR = 'C:\Users\A\Dropbox\OlaEEG\eeganalysis\MatlabCodes';
    BASE_DIR = fileparts(CODE_DIR);
end
if ~isfolder(fullfile(BASE_DIR, 'eeg_open_eye'))
    error('Folder eeg_open_eye not found in %s. Save this script in ...\\eeganalysis\\MatlabCodes.', BASE_DIR);
end

REVIEW = {
%   folder          name part        subjects
    'eeg_open_CI',   '_eeg_open_CI',  [2:9 11:25];     % all CI, eyes open (no 1, 10)
    'eeg_close_CI',  '_eeg_close_CI', 1:25;            % all CI, eyes closed
%   'eeg_open_eye',  '_eeg_open',     [15 16 19 21 22 29 32];   % NH muscle (later, if needed)
};

DEC_FILE      = fullfile(CODE_DIR, 'manual_IC_decisions_ADJeye_ICL.csv');  % read by script 3
SIDE_FILE     = fullfile(CODE_DIR, 'CI_implant_side.csv');
% electrodes over the implant (TP7/TP8, P7/P8 were removed in all subjects)
SIDE_CH = struct('R', {{'T8','FT8','CP4','FC4'}}, 'L', {{'T7','FT7','CP3','FC3'}});
SKIP_REVIEWED = true;    % true = subjects already in DEC_FILE are skipped
RANDOM_ORDER  = true;    % review subjects in random order (not group by group)

CHANNELS = {'Fp1','Fp2','F3','F4','F7','F8','FC3','FC4','FT7','FT8','C3','C4', ...
            'T7','T8','CP3','CP4','P3','P4','O1','O2','Fz','FCz','Cz','CPz','Pz','Oz'};
IN_TAG  = '_ucbip_hlpfilt0145';
ICL_TAG = '_ucbip_hlpfilt0145_ADJeye_ICL';
DEC_VARS = {'folder','subject','ICs_manual','ICLabel_of_removed','reason','date'};

%% ── EEGLAB ──────────────────────────────────────────────────────────────
if ~exist('pop_loadset', 'file')
    error('EEGLAB is not on the path. Run: addpath(''<eeglab folder>''); eeglab nogui');
end
eeglab nogui;
if ~exist('iclabel', 'file'), error('ICLabel plugin not found.'); end

%% ── IMPLANT SIDE ──────────────────────────────────────────────────────────
side_of = containers.Map('KeyType', 'double', 'ValueType', 'char');
if isfile(SIDE_FILE)
    T = readtable(SIDE_FILE, 'TextType', 'char');
    for k = 1:height(T)
        v = upper(strtrim(char(string(T.side(k)))));
        if ismember(v, {'R','L','B'}), side_of(T.subject(k)) = v; end
    end
    fprintf('Implant side (R/L/B) found for %d CI children in %s\n', side_of.Count, SIDE_FILE);
else
    warning('No %s: implant side not shown. Make it with columns subject,side (R/L/B).', SIDE_FILE);
end

%% ── LIST ────────────────────────────────────────────────────────────────
todo = cell(0, 3);
for d = 1:size(REVIEW, 1)
    for s = REVIEW{d, 3}
        todo(end+1, :) = {REVIEW{d,1}, REVIEW{d,2}, s}; %#ok<SAGROW>
    end
end
if SKIP_REVIEWED && isfile(DEC_FILE)
    D = read_decisions(DEC_FILE, DEC_VARS);
    done = false(size(todo, 1), 1);
    for k = 1:size(todo, 1)
        done(k) = any(strcmp(D(:,1), todo{k,1}) & cellfun(@(x) isequal(x, todo{k,3}), D(:,2)));
    end
    fprintf('%d subjects already reviewed (in %s), skipped.\n', sum(done), DEC_FILE);
    todo = todo(~done, :);
end
if RANDOM_ORDER
    rng('shuffle');
    todo = todo(randperm(size(todo, 1)), :);
end
fprintf('%d subjects to review.\n', size(todo, 1));

%% ── LOOP ────────────────────────────────────────────────────────────────
for t = 1:size(todo, 1)
    folder = todo{t,1};  part = todo{t,2};  s = todo{t,3};  id = num2str(s);
    sub_path = fullfile(BASE_DIR, folder, id);
    in_file  = fullfile(sub_path, [id part IN_TAG '.set']);
    ica_file = fullfile(sub_path, [id part '_MADE_ICA.mat']);
    icl_file = fullfile(sub_path, [id part ICL_TAG '.set']);
    fprintf('\n================ [%d/%d] %s %s ================\n', t, size(todo,1), folder, id);
    if ~isfile(in_file) || ~isfile(ica_file) || ~isfile(icl_file)
        fprintf(2, 'Missing file(s) for %s %s, skipped.\n', folder, id);
        continue
    end

    % same steps as script 3, up to the ICA (ICs not removed)
    EEG = pop_loadset('filename', [id part IN_TAG '.set'], 'filepath', sub_path);
    labels = {EEG.chanlocs.labels};
    keep = zeros(1, numel(CHANNELS));
    for c = 1:numel(CHANNELS)
        k = find(strcmpi(labels, CHANNELS{c}), 1);
        if isempty(k), error('channel %s not in file', CHANNELS{c}); end
        keep(c) = k;
    end
    EEG = pop_select(EEG, 'channel', keep);
    S = load(ica_file);
    if ~isempty(S.bad1), EEG = pop_select(EEG, 'nochannel', S.bad1); end
    if ~isempty(S.ica_bad_labels)
        EEG = pop_select(EEG, 'nochannel', find(ismember({EEG.chanlocs.labels}, S.ica_bad_labels)));
    end
    EEG.icawinv = S.icawinv;  EEG.icasphere = S.icasphere;
    EEG.icaweights = S.icaweights;  EEG.icachansind = S.icachansind;
    EEG.icaact = [];
    EEG = eeg_checkset(EEG);
    n_ic = size(EEG.icaweights, 1);

    % ICs removed automatically in script 3
    O = load(icl_file, '-mat');
    if isfield(O, 'EEG'), O = O.EEG; end
    auto = unique(O.etc.MADE.badICs(:)');     % ICs script 3 really removed
    left = setdiff(1:n_ic, auto);

    % ICLabel (same ICA -> same values as in script 3)
    EEG = iclabel(EEG, 'default');
    P   = EEG.etc.ic_classification.ICLabel.classifications;
    cls = EEG.etc.ic_classification.ICLabel.classes;
    cls = strrep(cls, 'Channel Noise', 'ChanNoise');
    cls = strrep(cls, 'Line Noise', 'LineNoise');

    % IC activations and spectra (2-s Hann windows, no overlap)
    act = (EEG.icaweights * EEG.icasphere) * double(EEG.data(EEG.icachansind, :));
    n   = round(2 * EEG.srate);
    nw  = floor(size(act, 2) / n);
    w   = 0.5 - 0.5*cos(2*pi*(0:n-1)/(n-1));
    f   = (0:floor(n/2)) * EEG.srate / n;
    fm  = f >= 1 & f <= 45;
    Pw  = zeros(n_ic, numel(f));
    for k = 1:n_ic
        x = reshape(act(k, 1:nw*n), n, nw) .* w(:);
        X = fft(x);
        Pw(k, :) = mean(abs(X(1:numel(f), :)).^2, 2)';
    end
    clear act

    % implant side and its electrodes (red on the maps)
    side = '?';
    if contains(folder, 'CI') && isKey(side_of, s), side = side_of(s); end
    side_ch = {};
    if any(side == 'R'), side_ch = [side_ch SIDE_CH.R]; end
    if any(side == 'L'), side_ch = [side_ch SIDE_CH.L]; end
    if side == 'B', side_ch = [SIDE_CH.R SIDE_CH.L]; end
    side_idx = find(ismember({EEG.chanlocs(EEG.icachansind).labels}, side_ch));

    % figure 1: maps, figure 2: spectra (same order)
    nl = numel(left);  nc = ceil(sqrt(nl * 1.5));  nr = ceil(nl / nc);
    ttl = cell(1, nl);
    for j = 1:nl
        k = left(j);  [pm, cm] = max(P(k, :));
        ttl{j} = {sprintf('IC %d', k), sprintf('%s %.2f', cls{cm}, pm)};
    end
    name = sprintf('%s %s | implant: %s | removed automatically: %s', folder, id, side, num2str(auto));
    f1 = figure('Name', ['MAPS  ' name], 'NumberTitle', 'off', 'Color', 'w', 'Units', 'normalized', 'Position', [0 0.05 0.5 0.85]);
    for j = 1:nl
        subplot(nr, nc, j);
        if isempty(side_idx)
            topoplot(EEG.icawinv(:, left(j)), EEG.chanlocs(EEG.icachansind), 'electrodes', 'off');
        else
            topoplot(EEG.icawinv(:, left(j)), EEG.chanlocs(EEG.icachansind), 'electrodes', 'off', ...
                     'emarker2', {side_idx, 'o', 'r', 4, 1});
        end
        title(ttl{j}, 'FontSize', 8);
    end
    f2 = figure('Name', ['SPECTRA  ' name], 'NumberTitle', 'off', 'Color', 'w', 'Units', 'normalized', 'Position', [0.5 0.05 0.5 0.85]);
    for j = 1:nl
        subplot(nr, nc, j);
        plot(f(fm), 10*log10(Pw(left(j), fm)), 'k', 'LineWidth', 1); hold on
        yl = ylim; plot([20 20], yl, ':', 'Color', [0.6 0.6 0.6]); ylim(yl);
        xlim([1 45]); set(gca, 'FontSize', 7); box off
        title(ttl{j}, 'FontSize', 8);
    end

    fprintf('Implant side: %s (red circles: %s)\n', side, strjoin(side_ch, ' '));
    fprintf('ICs: %d | removed automatically: %s | left: %d\n', n_ic, num2str(auto), nl);
    fprintf(['Commands:\n' ...
             '  p 12 15   more detail for ICs 12 and 15 (map, ERP image, spectrum)\n' ...
             '  t         scroll the IC time courses\n' ...
             '  r 12 15   REMOVE ICs 12 and 15 (you will be asked for the reason)\n' ...
             '  n         remove nothing (saved as reviewed)\n' ...
             '  s         skip this subject (nothing saved)\n' ...
             '  q         quit\n']);

    ics = [];  reason = '';  action = '';
    while isempty(action)
        cmd = strtrim(input('> ', 's'));
        if isempty(cmd), continue; end
        arg = str2num(cmd(2:end)); %#ok<ST2NM>
        switch lower(cmd(1))
            case 'p'
                for k = arg(:)'
                    if k >= 1 && k <= n_ic
                        pop_prop(EEG, 0, k, NaN, {'freqrange', [1 45]});
                    end
                end
            case 't'
                pop_eegplot(EEG, 0, 1, 0);
            case 'r'
                arg = unique(arg(:)');
                wrong = arg(~ismember(arg, left));
                if isempty(arg) || ~isempty(wrong)
                    fprintf(2, 'Give IC numbers from the figures (not already removed): %s\n', num2str(wrong));
                    continue
                end
                reason = strtrim(input('Reason (e.g. muscle T8 / implant T7): ', 's'));
                ics = arg;  action = 'save';
            case 'n'
                ics = [];  reason = 'none';  action = 'save';
            case 's'
                action = 'skip';
            case 'q'
                action = 'quit';
            otherwise
                fprintf(2, 'Unknown command.\n');
        end
    end
    close all   % maps, spectra and any pop_prop / scroll windows

    if strcmp(action, 'quit'), fprintf('Stopped. Decisions so far are in %s\n', DEC_FILE); break; end
    if strcmp(action, 'skip'), fprintf('Skipped, nothing saved.\n'); continue; end

    desc = arrayfun(@(k) sprintf('%d:%s %.2f', k, cls{find(P(k,:) == max(P(k,:)), 1)}, max(P(k,:))), ...
                    ics, 'UniformOutput', false);
    row = {folder, s, num2str(ics), strjoin(desc, '; '), strrep(reason, ',', ';'), ...
           datestr(now, 'yyyy-mm-dd HH:MM')};
    save_decision(DEC_FILE, DEC_VARS, row);
    fprintf('Saved: %s %s | ICs to remove: %s | %s\n', folder, id, row{3}, row{5});
end

fprintf('\nDecisions file: %s\n', DEC_FILE);
if isfile(DEC_FILE)
    a = strtrim(input('Apply the decisions now (script 3 for these subjects only -> _ADJeye_ICL_MAN)? y/n: ', 's'));
    if strcmpi(a, 'y')
        setenv('MADE_MANUAL_ONLY', '1');
        run(fullfile(CODE_DIR, 'script3_MADE_ICLabel_0145.m'));
    else
        fprintf('Later: run script4_manual_IC_review again (it skips reviewed subjects) and answer y.\n');
    end
end


%% ═══════════════════════════════════════════════════════════════════════
function C = read_decisions(f, vars)
    T = readtable(f, 'Delimiter', ',', 'TextType', 'char', 'Format', '%s%f%s%s%s%s');
    T.Properties.VariableNames = vars;
    C = table2cell(T);
end

function save_decision(f, vars, row)
% one row per folder+subject; a new decision replaces the old one
    if isfile(f)
        C = read_decisions(f, vars);
        old = strcmp(C(:,1), row{1}) & cellfun(@(x) isequal(x, row{2}), C(:,2));
        C = [C(~old, :); row];
    else
        C = row;
    end
    for k = 1:size(C, 1)                 % keep text columns as text
        for c = [1 3 4 5 6]
            if ~ischar(C{k,c}), C{k,c} = char(string(C{k,c})); end
        end
    end
    writetable(cell2table(C, 'VariableNames', vars), f);
end
