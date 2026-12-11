eegEC = load('EEG_EC_Group5.mat');
eegEO = load('EEG_EO_Group5.mat');

%% Part (c) 

fs = ALLEEG.srate; %fs = 250
function idx = getChannelIndices(chanlocs, targetLabels)
    allLabels = strtrim({chanlocs.labels});
    idx = zeros(1, numel(targetLabels));
    for k = 1:numel(targetLabels)
        idx(k) = find(strcmpi(allLabels, targetLabels{k}), 1);
    end
end
selectedChannels = {'TP7', 'TP8', 'Oz', 'Fz'};
channelsEC = getChannelIndices(eegEC.ALLEEG.chanlocs, selectedChannels);
channelsEO = getChannelIndices(eegEO.ALLEEG.chanlocs, selectedChannels);

% Log-log spectra-----------
win = hamming(2*fs); %overlapping window

% Eyes Closed (EC) 

figure
[pxx, f] = pwelch(double(eegEC.ALLEEG.data(channelsEC(1), :)), win, [], [], fs);
subplot(2, 2, 1)
loglog(f, pxx)
xlim([1 50])
title("Log-Log PSD EC - TP7")
xlabel("Frequency (Hz)")
ylabel("PSD")

[pxx, f] = pwelch(double(eegEC.ALLEEG.data(channelsEC(2), :)), win, [], [], fs);
subplot(2, 2, 2)
loglog(f, pxx)
xlim([1 50])
title("Log-Log PSD EC - TP8")
xlabel("Frequency (Hz)")
ylabel("PSD")

[pxx, f] = pwelch(double(eegEC.ALLEEG.data(channelsEC(3), :)), win, [], [], fs);
subplot(2, 2, 3)
loglog(f, pxx)
xlim([1 50])
title("Log-Log PSD EC - Oz")
xlabel("Frequency (Hz)")
ylabel("PSD")

[pxx, f] = pwelch(double(eegEC.ALLEEG.data(channelsEC(4), :)), win, [], [], fs);
subplot(2, 2, 4)
loglog(f, pxx)
xlim([1 50])
title("Log-Log PSD EC - Fz")
xlabel("Frequency (Hz)")
ylabel("PSD")

% Eyes Open (EO)
figure
[pxx, f] = pwelch(double(eegEO.ALLEEG.data(channelsEO(1), :)), win, [], [], fs);
subplot(2, 2, 1)
loglog(f, pxx)
xlim([1 50])
title("Log-Log PSD EO - TP7")
xlabel("Frequency (Hz)")
ylabel("PSD")

[pxx, f] = pwelch(double(eegEO.ALLEEG.data(channelsEO(2), :)), win, [], [], fs);
subplot(2, 2, 2)
loglog(f, pxx)
xlim([1 50])
title("Log-Log PSD EO - TP8")
xlabel("Frequency (Hz)")
ylabel("PSD")

[pxx, f] = pwelch(double(eegEO.ALLEEG.data(channelsEO(3), :)), win, [], [], fs);
subplot(2, 2, 3)
loglog(f, pxx)
xlim([1 50])
title("Log-Log PSD EO - Oz")
xlabel("Frequency (Hz)")
ylabel("PSD")

[pxx, f] = pwelch(double(eegEO.ALLEEG.data(channelsEO(4), :)), win, [], [], fs);
subplot(2, 2, 4)
loglog(f, pxx)
xlim([1 50])
title("Log-Log PSD EO - Fz")
xlabel("Frequency (Hz)")
ylabel("PSD")


% Linear fitting-----------
idx = (f >= 2 & f <= 40) & ~(f >= 8 & f <= 13); %Keep other frequencies, exclude alpha (8-13)
x_ec = log10(f(idx));
y_ec = log10(pxx(idx));
p_ec = polyfit(x_ec, y_ec, 1);   % y = p_ec(1)*x + p_ec(2)

chi_ec = -p_ec(1);               % slope is -chi
b_ec   =  p_ec(2);               % intercept is b
y_hat_ec = polyval(p_ec, x_ec);
res_ec   = y_ec - y_hat_ec;
R2_ec    = 1 - sum(res_ec.^2) / sum((y_ec - mean(y_ec)).^2);

fprintf('EC -> b = %.4f, chi = %.4f, R^2 = %.4f\n', b_ec, chi_ec, R2_ec);
