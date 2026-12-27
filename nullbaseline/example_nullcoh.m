% EXAMPLE_NULLCOH  Worked example on the sample data that ships with EEGLAB.
%
% Run it from the MATLAB (or Octave) prompt once EEGLAB is on the path:
%
%   eeglab nogui        % or plain "eeglab" for the window
%   example_nullcoh
%
% It uses only EEGLAB's own sample files (sample_data/eeglab_data.set, a
% continuous 32-channel recording at 128 Hz, and
% sample_data/eeglab_data_epochs_ica.set, the same recording cut into 80
% epochs of 3 s) and walks through the four surrogate methods and the
% batch mode. For the shortest possible start, see quickstart_nullcoh.
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

sampledir = fullfile(fileparts(which('eeglab.m')), 'sample_data');
if ~exist(fullfile(sampledir, 'eeglab_data.set'), 'file')
    error('example_nullcoh: start EEGLAB first, so that sample_data can be found');
end

%% 1. One continuous dataset: phase randomization and time shift
EEG = pop_loadset('filename', 'eeglab_data.set', 'filepath', sampledir);

% Two neighboring occipital channels and one long-range pair, alpha band.
pairs = {'O1' 'O2'; 'Fz' 'Cz'; 'FPz' 'Oz'};

EEG = pop_nullcoh(EEG, 'pairs', pairs, 'band', [8 12], 'winsec', 2, ...
                  'overlap', 0.5, 'nsurr', 999, 'method', 'phase', 'seed', 1);
phase_res = EEG.etc.nullbaseline;

EEG = pop_nullcoh(EEG, 'pairs', pairs, 'band', [8 12], 'winsec', 2, ...
                  'overlap', 0.5, 'nsurr', 999, 'method', 'shift', 'seed', 1, ...
                  'plot', 'off');
shift_res = EEG.etc.nullbaseline;

% Reading the table: "observed" is the raw coherence, "floor" what the same
% pipeline gives on surrogates, "corrected" the difference, and p the share
% of surrogates at or above the observed value. Scalp channels share signal
% by volume conduction, and both nulls here break all sharing between the
% two channels, so a small p says the two channels share signal; it does
% not by itself say two brain regions are coupled. "p (fdr)" is the same p
% corrected for testing three pairs, and the figure marks with black dots
% the frequencies that survive the correction across the whole spectrum.

%% 2. Epoched data: pseudo-pairs across trials
EPO = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', sampledir);
EPO = pop_nullcoh(EPO, 'pairs', pairs, 'band', [8 12], 'winsec', 1, ...
                  'overlap', 0.5, 'nsurr', 999, 'method', 'pseudo', 'seed', 1, ...
                  'plot', 'off');
pseudo_res = EPO.etc.nullbaseline;

% Pseudo-pairs keep each trial's own signal and the shared timing of the
% task, and break the pairing of channel X and channel Y within a trial.

%% 3. Several datasets: the swapped-recording null
% With three or more datasets, channel X from one dataset is paired with
% channel Y from another. With one dataset per person this is the
% inter-subject null. EEGLAB's sample has one person, so here the recording
% is cut into four consecutive pieces and treated as four sessions. That is
% an inter-session null: it breaks the simultaneity of the two channels,
% not the person, and should be reported as such.
pieces = [0 59; 59 118; 118 177; 177 236];   % seconds
for k = 1:size(pieces, 1)
    SES(k) = pop_select(EEG, 'time', pieces(k, :)); %#ok<SAGROW>
end
SES = pop_nullcoh(SES, 'pairs', pairs, 'band', [8 12], 'winsec', 2, ...
                  'overlap', 0.5, 'method', 'intersubject', 'plot', 'off');
session_res = SES(1).etc.nullbaseline;

% With four datasets every re-pairing is used once (23 of them), so the null
% has no sampling error and the smallest p it can give is 1/24. Use more
% datasets for a finer p.

%% Without EEGLAB's dataset structure
% nullcoh works on any channels x samples (x trials) array:
res = nullcoh(double(EEG.data), EEG.srate, [30 32], 'band', [8 12], ...
              'winsec', 2, 'nsurr', 999, 'method', 'phase', 'seed', 1);

%% A whole folder at once
% nullcoh_batch loads every .set file in a folder and writes one CSV table
% with raw p, p corrected across each file's pairs, and p corrected across
% the whole batch. Here the four pieces from section 3 are saved to a
% temporary folder first.
batchdir = fullfile(tempdir, 'nullcoh_batch_example');
if ~exist(batchdir, 'dir')
    mkdir(batchdir);
end
for k = 1:numel(SES)
    pop_saveset(SES(k), 'filename', sprintf('piece%d.set', k), 'filepath', batchdir);
end
out = nullcoh_batch(batchdir, 'pairs', pairs, 'nsurr', 199, 'method', 'phase');
disp(out.table);
