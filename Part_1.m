eegEC = load('EEG_EC_Group5.mat');
eegEO = load('EEG_EO_Group5.mat');

fs = 250; % Hertz
delta_t = 30; % Seconds
time_axis = 1:delta_t*fs;

%% Part (a) (i)
channelsEC = [44, 48, 25, 5]; % In order: [TP7, TP8, Oz, Fz]
channelsEO = [44, 48, 25, 5]; % In order: [TP7, TP8, Oz, Fz]
channelNames = [
    "TP7 (Left temporal lobe)", ...
    "TP8 (Right temporal lobe)", ...
    "Oz (Occipital lobe)", ...
    "Fz (Frontal lobe)"
];

% Signal and spectra plots
function [] = plotTimeSeriesForChannel(eeg, channel, channelName, subplotIndex, t, time_axis, name, figHandle)
figure(figHandle)
subplot(3, 1, subplotIndex);
plot(t, eeg.ALLEEG.data(channel, time_axis), "DisplayName", name);
title("Channel " + channelName)
ylabel("Amplitude (\muV)")
ylim([-25, 25])
xlabel("Time (s)")
legend
end

function [] = plotPeriodogramForChannel(eeg, channel, channelName, subplotIndex, fs, time_axis, name, figHandle)
figure(figHandle)
subplot(3, 1, subplotIndex);
[pxx, f] = periodogram(eeg.ALLEEG.data(channel, time_axis), [], [], fs);
plot(f, pxx, "DisplayName", name);
title("Periodogram of channel " + channelName)
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
ylim([10^-10, 10^0.2])
yscale log
legend
end

function [] = plotWelchForChannel(eeg, channel, channelName, subplotIndex, fs, time_axis, name, figHandle)
figure(figHandle)
subplot(3, 1, subplotIndex);
[pxx, f] = pwelch(eeg.ALLEEG.data(channel, time_axis), [], [], [], fs);
plot(f, pxx, "DisplayName", name);
title("Welch's PSD estimate of channel " + channelName)
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
ylim([10^-10, 10^0.2])
yscale log
legend
end

function [] = plotSignalAndSpectra(eeg, channels, channelNames, fs, time_axis, name, figs)
t = (time_axis - 1) / fs;
numChannels = numel(channels);

for k = 1:numChannels
    % Time series plot
    plotTimeSeriesForChannel(eeg, channels(k), channelNames(k), 1, t, time_axis, name, figs(k))
    hold on

    % Periodogram plot
    plotPeriodogramForChannel(eeg, channels(k), channelNames(k), 2, fs, time_axis, name, figs(k))
    hold on

    % Welch's method plot
    plotWelchForChannel(eeg, channels(k), channelNames(k), 3, fs, time_axis, name, figs(k))
    hold on
end
end

numChannels = numel(channelsEC);
figs = gobjects(1, numChannels);
for k = 1:numChannels
    figs(k) = figure;
end

plotSignalAndSpectra(eegEC, channelsEC, channelNames, fs, time_axis, "EC", figs);
plotSignalAndSpectra(eegEO, channelsEO, channelNames, fs, time_axis, "EO", figs);

%% Part (a) (ii)
% PSD approximation with different time windows
channel = 5; % Fz
times = [10, 20, 30, 40, 50, 120];

function[]=plotPSDForInterval(eeg, timeSeconds, channel, channelName, subplotRow, totalRows, fs)
time_axis = 1:timeSeconds*fs;
subplot(totalRows, 1, subplotRow);
[pxx, f] = pwelch(eeg.ALLEEG.data(channel, time_axis), [], [], [], fs);
plot(f, pxx)
title("Welch's PSD estimate of channel " + channelName + " with \Deltat=" + timeSeconds + " s")
xlabel("Frequency (Hz)")
ylabel("log(Magnitude)")
yscale log
end

figure
totalRows = numel(times);
for k = 1:totalRows
    plotPSDForInterval(eegEO, times(k), channel, "Fz (Frontal lobe)", k, totalRows, fs)
end



%% Part (b)
delta_pass = [0.5, 4];
theta_pass = [4, 8];
alpha_pass = [8, 15];
beta_pass = [15, 32];
gamma_pass = [32, 45];

function [] = plotFilterAndBand(eeg, timeSeconds, channel, channelName, componentName, fs, cutoffs, subplotRow, totalRows, name, figFilter, figSignal)
delta_f = max(0.25*cutoffs(1), 2.0); % As recommended by Widmann et al. (2015)
if cutoffs(1) - delta_f/2 <= 0
    fc = (cutoffs(2) + delta_f/2) / (fs/2); % Per Widmann et al. (2015), use a lowpass filter for delta component
else
    fc = [cutoffs(1) - delta_f/2, cutoffs(2) + delta_f/2]; % Adjust cutoffs for MATLAB's default filter behaviour
end

M = ceil(3.3 * fs / delta_f); % Round M to nearest whole value
M = M + mod(M, 2); % Ensure M is even
b = fir1(M, fc / (fs/2));
y = filtfilt(b, 1, double(eeg.ALLEEG.data(channel, :)));

% Plot magnitude response
figure(figFilter)
subplot(totalRows, 2, (subplotRow-1)*2 + 1)
[H, f] = freqz(b, 1, [], fs);
mag = 20*log10(abs(H));
plot(f, mag)
title("Magnitude response of filter for " + componentName + " component")
xlabel('Frequency (Hz)')
ylabel('Gain (dB)')

% Plot phase response
figure(figFilter)
subplot(totalRows, 2, (subplotRow-1)*2 + 2)
phase = rad2deg(unwrap(angle(H)));
plot(f, phase)
title("Phase response of filter for " + componentName + " component")
xlabel('Frequency (Hz)')
ylabel('Phase (deg)')

% Plot `timeSeconds`-long preview of the filtered signal
figure(figSignal)
subplot(totalRows, 1, subplotRow)
nSamples = timeSeconds * fs;
t = (0:nSamples - 1) / fs;
plot(t, y(1:nSamples), 'DisplayName', name)
title("Resulting signal for " + componentName + " component from channel " + channelName)
xlabel('Time (s)')
ylabel('Amplitude (\muV)')
ylim([-3, 3])
legend
hold on
end

figFilter = figure();
figSignal = figure;

% Eyes open
plotFilterAndBand(eegEO, 30, 5, "Fz (Frontal lobe)", "\delta", fs, delta_pass, 1, 5, "EO", figFilter, figSignal)
plotFilterAndBand(eegEO, 30, 5, "Fz (Frontal lobe)", "\theta", fs, theta_pass, 2, 5, "EO", figFilter, figSignal)
plotFilterAndBand(eegEO, 30, 5, "Fz (Frontal lobe)", "\alpha", fs, alpha_pass, 3, 5, "EO", figFilter, figSignal)
plotFilterAndBand(eegEO, 30, 5, "Fz (Frontal lobe)", "\beta", fs, beta_pass, 4, 5, "EO", figFilter, figSignal)
plotFilterAndBand(eegEO, 30, 5, "Fz (Frontal lobe)", "\gamma", fs, gamma_pass, 5, 5, "EO", figFilter, figSignal)

% Eyes closed
plotFilterAndBand(eegEC, 30, 5, "Fz (Frontal lobe)", "\delta", fs, delta_pass, 1, 5, "EC", figFilter, figSignal)
plotFilterAndBand(eegEC, 30, 5, "Fz (Frontal lobe)", "\theta", fs, theta_pass, 2, 5, "EC", figFilter, figSignal)
plotFilterAndBand(eegEC, 30, 5, "Fz (Frontal lobe)", "\alpha", fs, alpha_pass, 3, 5, "EC", figFilter, figSignal)
plotFilterAndBand(eegEC, 30, 5, "Fz (Frontal lobe)", "\beta", fs, beta_pass, 4, 5, "EC", figFilter, figSignal)
plotFilterAndBand(eegEC, 30, 5, "Fz (Frontal lobe)", "\gamma", fs, gamma_pass, 5, 5, "EC", figFilter, figSignal)