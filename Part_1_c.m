eegEC = load('EEG_EC_Group5.mat');
eegEO = load('EEG_EO_Group5.mat');

%% Part (c)
fs = eegEC.ALLEEG.srate; % fs = 250
selectedChannels = {'TP7', 'TP8', 'Oz', 'Fz'};
channelsEC = getChannelIndices(eegEC.ALLEEG.chanlocs, selectedChannels);
channelsEO = getChannelIndices(eegEO.ALLEEG.chanlocs, selectedChannels);

% Log-log spectra -----------
win = hamming(2*fs); % overlapping window

%TP7
figure
[pxx_ec_tp7, f] = pwelch(double(eegEC.ALLEEG.data(channelsEC(1), :)), win, [], [], fs);
subplot(2, 2, 1)
loglog(f, pxx_ec_tp7)
title("Log-Log PSD - TP7")
xlabel("Frequency (Hz)")
ylabel("PSD (\muV^2/Hz)")
ylim([1e-6 1e2])
hold on
[pxx_eo_tp7, ~] = pwelch(double(eegEO.ALLEEG.data(channelsEO(1), :)), win, [], [], fs);
subplot(2, 2, 1)
loglog(f, pxx_eo_tp7)
title("Log-Log PSD - TP7")
xlabel("Frequency (Hz)")
ylabel("PSD (\muV^2/Hz)")
ylim([1e-6 1e2])
legend(sprintf('EC'), ...
       sprintf('EO'), ...
       'Location', 'southwest')
hold off

%TP8
[pxx_ec_tp8, ~] = pwelch(double(eegEC.ALLEEG.data(channelsEC(2), :)), win, [], [], fs);
subplot(2, 2, 2)
loglog(f, pxx_ec_tp8)
title("Log-Log PSD - TP8")
xlabel("Frequency (Hz)")
ylabel("PSD (\muV^2/Hz)")
ylim([1e-6 1e2])
hold on 
[pxx_eo_tp8, ~] = pwelch(double(eegEO.ALLEEG.data(channelsEO(2), :)), win, [], [], fs);
subplot(2, 2, 2)
loglog(f, pxx_eo_tp8)
title("Log-Log PSD - TP8")
xlabel("Frequency (Hz)")
ylabel("PSD (\muV^2/Hz)")
ylim([1e-6 1e2])
legend(sprintf('EC'), ...
       sprintf('EO'), ...
       'Location', 'southwest')
hold off

%Oz
[pxx_ec_oz, ~] = pwelch(double(eegEC.ALLEEG.data(channelsEC(3), :)), win, [], [], fs);
subplot(2, 2, 3)
loglog(f, pxx_ec_oz)
title("Log-Log PSD EC - Oz")
xlabel("Frequency (Hz)")
ylabel("PSD (\muV^2/Hz)")
ylim([1e-6 1e2])
hold on
[pxx_eo_oz, ~] = pwelch(double(eegEO.ALLEEG.data(channelsEO(3), :)), win, [], [], fs);
subplot(2, 2, 3)
loglog(f, pxx_eo_oz)
title("Log-Log PSD EO - Oz")
xlabel("Frequency (Hz)")
ylabel("PSD (\muV^2/Hz)")
ylim([1e-6 1e2])
legend(sprintf('EC'), ...
       sprintf('EO'), ...
       'Location', 'southwest')
hold off

%Fz
[pxx_ec_fz, ~] = pwelch(double(eegEC.ALLEEG.data(channelsEC(4), :)), win, [], [], fs);
subplot(2, 2, 4)
loglog(f, pxx_ec_fz)
title("Log-Log PSD EC - Fz")
xlabel("Frequency (Hz)")
ylabel("PSD (\muV^2/Hz)")
ylim([1e-6 1e2])
hold on
[pxx_eo_fz, ~] = pwelch(double(eegEO.ALLEEG.data(channelsEO(4), :)), win, [], [], fs);
subplot(2, 2, 4)
loglog(f, pxx_eo_fz)
title("Log-Log PSD EO - Fz")
xlabel("Frequency (Hz)")
ylabel("PSD (\muV^2/Hz)")
ylim([1e-6 1e2])
legend(sprintf('EC'), ...
       sprintf('EO'), ...
       'Location', 'southwest')
hold off

% Save all 8 PSDs + frequency vector for Python (specparam)
save('psd_ec_eo.mat', 'f', ...
'pxx_ec_tp7', 'pxx_ec_tp8', 'pxx_ec_oz', 'pxx_ec_fz', ...
'pxx_eo_tp7', 'pxx_eo_tp8', 'pxx_eo_oz', 'pxx_eo_fz');

% a) Linear fitting----------

% Group the 4 PSD vectors for EC and EO in channel order: TP7, TP8, Oz, Fz
pxx_ec_all = {pxx_ec_tp7, pxx_ec_tp8, pxx_ec_oz, pxx_ec_fz};
pxx_eo_all = {pxx_eo_tp7, pxx_eo_tp8, pxx_eo_oz, pxx_eo_fz};

nCh = numel(selectedChannels);
b_ec = zeros(1, nCh); %offset EC
chi_ec = zeros(1, nCh); %slope EC
R2_ec = zeros(1, nCh); %R2 EC

b_eo = zeros(1, nCh); %offset EO    
chi_eo = zeros(1, nCh); %slope EO
R2_eo = zeros(1, nCh); %R2 EO

idx = (f >= 2 & f <= 40) & ~(f >= 8 & f <= 13); %specifying the frequency range needed
x = log10(f(idx)); %f comes from above plotted spectra

for k = 1:nCh
% --- EC fit ---
y_ec = log10(pxx_ec_all{k}(idx));
p_ec = polyfit(x, y_ec, 1);
chi_ec(k) = -p_ec(1);
b_ec(k) = p_ec(2);
res_ec = y_ec - polyval(p_ec, x);
R2_ec(k) = 1 - sum(res_ec.^2) / sum((y_ec - mean(y_ec)).^2);


% --- EO fit ---
y_eo = log10(pxx_eo_all{k}(idx));
p_eo = polyfit(x, y_eo, 1); %returns [slope, intercept]
chi_eo(k) = -p_eo(1);
b_eo(k) = p_eo(2);
res_eo = y_eo - polyval(p_eo, x);
R2_eo(k) = 1 - sum(res_eo.^2) / sum((y_eo - mean(y_eo)).^2); %R2 calculation

fprintf('%-4s | EC: b = %7.4f, chi = %6.4f, R2 = %6.4f | EO: b = %7.4f, chi = %6.4f, R2 = %6.4f\n', ...
selectedChannels{k}, b_ec(k), chi_ec(k), R2_ec(k), b_eo(k), chi_eo(k), R2_eo(k));
end

%residual plot
figure;
for k = 1:nCh
    subplot(2, 2, k)
    plot(x, res_ec, '.-')
    hold on
    plot(x, res_eo, '.-')
    yline(0, 'k--')
    hold off
    
    title(sprintf('Residuals - %s', selectedChannels{k}))
    xlabel('log_{10}(f)')
    ylabel('Residual (Power/Hz)')
    legend(sprintf('EC (R^2 = %.2f)', R2_ec(k)), ...
           sprintf('EO (R^2 = %.2f)', R2_eo(k)), ...
           'Location', 'northwest')
    
end

% d) Absolute power calculation 
bands = [4 8; 8 13; 13 30]; % Theta, Alpha, Beta
names = {'Theta', 'Alpha', 'Beta'};

for k = 1:numel(selectedChannels)
p_ec = pxx_ec_all{k};
p_eo = pxx_eo_all{k};

%fitted 1/f curve: 10^(b - chi * log10(f))
ap_ec = 10.^(b_ec(k) - chi_ec(k) * log10(f));
ap_eo = 10.^(b_eo(k) - chi_eo(k) * log10(f));
%substract the aperiodic component
sub_ec = max(p_ec - ap_ec, 0);
sub_eo = max(p_eo - ap_eo, 0);

fprintf('\n--- %s ---\n', selectedChannels{k});
for m = 1:3
idx = (f >= bands(m, 1) & f <= bands(m, 2));

raw_ec = trapz(f(idx), p_ec(idx)); %raw band power
raw_eo = trapz(f(idx), p_eo(idx));
c_ec = trapz(f(idx), sub_ec(idx)); %corrected bandpower
c_eo = trapz(f(idx), sub_eo(idx));

fprintf('%-5s | EC raw->sub: %6.3f -> %6.3f | EO raw->sub: %6.3f -> %6.3f | d(EC-EO) raw=%+6.3f, sub=%+6.3f\n', ...
names{m}, raw_ec, c_ec, raw_eo, c_eo, raw_ec - raw_eo, c_ec - c_eo);
end
end

%helper function
function idx = getChannelIndices(chanlocs, targetLabels)
allLabels = strtrim({chanlocs.labels});
idx = zeros(1, numel(targetLabels));
for k = 1:numel(targetLabels)
idx(k) = find(strcmpi(allLabels, targetLabels{k}), 1);
end
end

%% Part (d)

%Quantifying vigilance
%{ 
Selected channels are O2,Oz and F3,F4. 
Ratio of alpha/delta+theta+alpha was used to quantify vigilance.
%}

fs = 250;                 % Sampling rate (Hz)
win = 3 * fs;             % 3-second window in samples
step = win;               % Non-overlapping 3-second steps
vigilanceChannels = {'O2', 'Oz', 'F3', 'F4'};

nEpochs = floor(min(size(eegEC.ALLEEG.data, 2), size(eegEO.ALLEEG.data, 2)) / step);
nCh = numel(vigilanceChannels);

smoothWin = 5; % Moving average over 5 epochs

idxP_EC = getChannelIndices(eegEC.ALLEEG.chanlocs, {'O2', 'Oz'});
idxF_EC = getChannelIndices(eegEC.ALLEEG.chanlocs, {'F3', 'F4'});

idxP_EO = getChannelIndices(eegEO.ALLEEG.chanlocs, {'O2', 'Oz'});
idxF_EO = getChannelIndices(eegEO.ALLEEG.chanlocs, {'F3', 'F4'});

% --- Eyes Closed (EC) ---
[pEC, tEC] = getRatioSeries(eegEC.ALLEEG.data, idxP_EC, win, step, fs, smoothWin);
[fEC, ~]   = getRatioSeries(eegEC.ALLEEG.data, idxF_EC, win, step, fs, smoothWin);

figure;
plot(tEC, pEC, '-o', tEC, fEC, '-s');
grid on;
xlabel('Time (s)');
ylabel('Vigilance Index');
ylim([0,1]);
title('Eyes Closed (EC)');
legend('O2, Oz', 'F3, F4', 'Location', 'best');

% --- Eyes Open (EO) ---
[pEO, tEO] = getRatioSeries(eegEO.ALLEEG.data, idxP_EO, win, step, fs, smoothWin);
[fEO, ~]   = getRatioSeries(eegEO.ALLEEG.data, idxF_EO, win, step, fs, smoothWin);

figure;
plot(tEO, pEO, '-o', tEO, fEO, '-s');
grid on;
xlabel('Time (s)');
ylabel('Vigilance Index');
ylim([0,1]);
title('Eyes Open (EO)');
legend('O2, Oz', 'F3, F4 (Frontal)', 'Location', 'best');

function [rSmooth, t] = getRatioSeries(data, chIdx, win, step, fs, smoothWin)
    data = double(data);
    nEp = floor((size(data, 2) - win) / step) + 1;
    rCh = zeros(numel(chIdx), nEp);
    
    for c = 1:numel(chIdx)
        sig = data(chIdx(c), :);
        for ep = 1:nEp
            i1 = (ep - 1) * step + 1;
            [pxx, f] = pwelch(sig(i1:i1+win-1), hann(win), [], [], fs);
            pa = trapz(f(f >= 8 & f <= 12), pxx(f >= 8 & f <= 12));
            pTotal = trapz(f(f >= 2 & f <= 12), ...
               pxx(f >= 2 & f <= 12));
            rCh(c, ep) = pa / pTotal;
        end
    end
    
    rSmooth = movmean(mean(rCh, 1), smoothWin);
    t = (((0:nEp-1) * step) + win/2) / fs;
end