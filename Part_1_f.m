eegEC = load('EEG_EC_Group5.mat');
eegEO = load('EEG_EO_Group5.mat');

fs = 250; % Hertz

%% Part (f)

alpha_pass = [8, 15]; % Hertz

% Find longest time common to all channels in EC and EO data
N_max = min(size(eegEC.ALLEEG.data, 2), size(eegEO.ALLEEG.data, 2));
time_axis = 1:N_max*fs;

% Compute Welch's PSD across all channels
[pxxEC, ~] = pwelch(double(eegEC.ALLEEG.data(:, 1:N_max))', [], [] ,[], fs);
[pxxEO, f] = pwelch(double(eegEO.ALLEEG.data(:, 1:N_max))', [], [] ,[], fs);

% Compute α-power
alphaBins = (f >= alpha_pass(1) & (f <= alpha_pass(2)));
% Integrating over Welch's PSD approx. frequency bins included in
% `alpha_pass`
P_alpha_EC = trapz(f(alphaBins), pxxEC(alphaBins, :), 1);
P_alpha_EO = trapz(f(alphaBins), pxxEO(alphaBins, :), 1);

% Compute α-reactivity per channel
rel_react = (P_alpha_EC - P_alpha_EO) ./ P_alpha_EC;
delta_P_dB = 10*log10(P_alpha_EC ./ P_alpha_EO);

% Plot relative reactivity
figure
topoplot(rel_react, eegEC.ALLEEG.chanlocs, 'electrodes', 'labels', 'style', 'both', 'plotrad', max([eegEC.ALLEEG.chanlocs.radius]));
colorbar
title("Relative Eyes open-to-Eyes closed \alpha-reactivity map")

figure
topoplot(delta_P_dB, eegEC.ALLEEG.chanlocs, 'electrodes', 'labels', 'style', 'both', 'plotrad', max([eegEC.ALLEEG.chanlocs.radius]));
colorbar
title("Log-\alpha-power change in Eyes open-to-Eyes closed states")