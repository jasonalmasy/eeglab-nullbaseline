% QUICKSTART_NULLCOH  The shortest way to try the plugin (about a minute).
%
%   eeglab nogui
%   quickstart_nullcoh
%
% Loads EEGLAB's sample recording, tests alpha-band coherence between two
% occipital channels against 999 phase-randomized surrogates, prints the
% table and draws the spectrum against the surrogate floor and 95th
% percentile. Everything else (other surrogate methods, epoched data,
% several subjects, a folder at once) is in example_nullcoh.
%
% Copyright (c) 2026 Jason Almasy. BSD-3-Clause license (see LICENSE).

EEG = pop_loadset('filename', 'eeglab_data.set', ...
                  'filepath', fullfile(fileparts(which('eeglab.m')), 'sample_data'));
EEG = pop_nullcoh(EEG, 'pairs', {'O1' 'O2'}, 'band', [8 12], 'nsurr', 999);
