eegEC = load('EEG_EC_Group5.mat');
eegEO = load('EEG_EO_Group5.mat');

%% Part (c)
fs = eegEC.ALLEEG.srate; % fs = 250
selectedChannels = {'TP7', 'TP8', 'Oz', 'Fz'};
channelsEC = getChannelIndices(eegEC.ALLEEG.chanlocs, selectedChannels);
channelsEO = getChannelIndices(eegEO.ALLEEG.chanlocs, selectedChannels);

% Log-log spectra -----------
win = hamming(2*fs); % overlapping window

% Eyes Closed (EC)
figure
[pxx_ec_tp7, f] = pwelch(double(eegEC.ALLEEG.data(channelsEC(1), :)), win, [], [], fs);
subplot(2, 2, 1)
loglog(f, pxx_ec_tp7)
xlim([1 50])
title("Log-Log PSD EC - TP7")
xlabel("Frequency (Hz)")
ylabel("PSD")

[pxx_ec_tp8, ~] = pwelch(double(eegEC.ALLEEG.data(channelsEC(2), :)), win, [], [], fs);
subplot(2, 2, 2)
loglog(f, pxx_ec_tp8)
xlim([1 50])
title("Log-Log PSD EC - TP8")
xlabel("Frequency (Hz)")
ylabel("PSD")

[pxx_ec_oz, ~] = pwelch(double(eegEC.ALLEEG.data(channelsEC(3), :)), win, [], [], fs);
subplot(2, 2, 3)
loglog(f, pxx_ec_oz)
xlim([1 50])
title("Log-Log PSD EC - Oz")
xlabel("Frequency (Hz)")
ylabel("PSD")

[pxx_ec_fz, ~] = pwelch(double(eegEC.ALLEEG.data(channelsEC(4), :)), win, [], [], fs);
subplot(2, 2, 4)
loglog(f, pxx_ec_fz)
xlim([1 50])
title("Log-Log PSD EC - Fz")
xlabel("Frequency (Hz)")
ylabel("PSD")

% Eyes Open (EO)
figure
[pxx_eo_tp7, ~] = pwelch(double(eegEO.ALLEEG.data(channelsEO(1), :)), win, [], [], fs);
subplot(2, 2, 1)
loglog(f, pxx_eo_tp7)
xlim([1 50])
title("Log-Log PSD EO - TP7")
xlabel("Frequency (Hz)")
ylabel("PSD")

[pxx_eo_tp8, ~] = pwelch(double(eegEO.ALLEEG.data(channelsEO(2), :)), win, [], [], fs);
subplot(2, 2, 2)
loglog(f, pxx_eo_tp8)
xlim([1 50])
title("Log-Log PSD EO - TP8")
xlabel("Frequency (Hz)")
ylabel("PSD")

[pxx_eo_oz, ~] = pwelch(double(eegEO.ALLEEG.data(channelsEO(3), :)), win, [], [], fs);
subplot(2, 2, 3)
loglog(f, pxx_eo_oz)
xlim([1 50])
title("Log-Log PSD EO - Oz")
xlabel("Frequency (Hz)")
ylabel("PSD")

[pxx_eo_fz, ~] = pwelch(double(eegEO.ALLEEG.data(channelsEO(4), :)), win, [], [], fs);
subplot(2, 2, 4)
loglog(f, pxx_eo_fz)
xlim([1 50])
title("Log-Log PSD EO - Fz")
xlabel("Frequency (Hz)")
ylabel("PSD")

% Save all 8 PSDs + frequency vector for Python (specparam)
save('psd_ec_eo.mat', 'f', ...
'pxx_ec_tp7', 'pxx_ec_tp8', 'pxx_ec_oz', 'pxx_ec_fz', ...
'pxx_eo_tp7', 'pxx_eo_tp8', 'pxx_eo_oz', 'pxx_eo_fz');

% Linear fitting

% Group the 4 PSD vectors for EC and EO in channel order: TP7, TP8, Oz, Fz
pxx_ec_all = {pxx_ec_tp7, pxx_ec_tp8, pxx_ec_oz, pxx_ec_fz};
pxx_eo_all = {pxx_eo_tp7, pxx_eo_tp8, pxx_eo_oz, pxx_eo_fz};

nCh = numel(selectedChannels);
b_ec = zeros(1, nCh);
chi_ec = zeros(1, nCh);
R2_ec = zeros(1, nCh);

b_eo = zeros(1, nCh);
chi_eo = zeros(1, nCh);
R2_eo = zeros(1, nCh);

idx = (f >= 2 & f <= 40) & ~(f >= 8 & f <= 13);
x = log10(f(idx));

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
p_eo = polyfit(x, y_eo, 1);
chi_eo(k) = -p_eo(1);
b_eo(k) = p_eo(2);
res_eo = y_eo - polyval(p_eo, x);
R2_eo(k) = 1 - sum(res_eo.^2) / sum((y_eo - mean(y_eo)).^2);

fprintf('%-4s | EC: b = %7.4f, chi = %6.4f, R2 = %6.4f | EO: b = %7.4f, chi = %6.4f, R2 = %6.4f\n', ...
selectedChannels{k}, b_ec(k), chi_ec(k), R2_ec(k), b_eo(k), chi_eo(k), R2_eo(k));
end

% Local helper function
function idx = getChannelIndices(chanlocs, targetLabels)
allLabels = strtrim({chanlocs.labels});
idx = zeros(1, numel(targetLabels));
for k = 1:numel(targetLabels)
idx(k) = find(strcmpi(allLabels, targetLabels{k}), 1);
end
end


bands = [4 8; 8 13; 13 30]; % Theta, Alpha, Beta
names = {'Theta', 'Alpha', 'Beta'};

for k = 1:numel(selectedChannels)
p_ec = pxx_ec_all{k};
p_eo = pxx_eo_all{k};

% Fitted 1/f curve: 10^(b - chi * log10(f))
ap_ec = 10.^(b_ec(k) - chi_ec(k) * log10(f));
ap_eo = 10.^(b_eo(k) - chi_eo(k) * log10(f));

sub_ec = max(p_ec - ap_ec, 0);
sub_eo = max(p_eo - ap_eo, 0);

fprintf('\n--- %s ---\n', selectedChannels{k});
for m = 1:3
idx = (f >= bands(m, 1) & f <= bands(m, 2));

raw_ec = trapz(f(idx), p_ec(idx));
raw_eo = trapz(f(idx), p_eo(idx));
c_ec = trapz(f(idx), sub_ec(idx));
c_eo = trapz(f(idx), sub_eo(idx));

fprintf('%-5s | EC raw->sub: %6.3f -> %6.3f | EO raw->sub: %6.3f -> %6.3f | d(EC-EO) raw=%+6.3f, sub=%+6.3f\n', ...
names{m}, raw_ec, c_ec, raw_eo, c_eo, raw_ec - raw_eo, c_ec - c_eo);
end
end
