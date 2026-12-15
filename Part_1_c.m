eegEC = load('EEG_EC_Group5.mat');
eegEO = load('EEG_EO_Group5.mat');

%% Part (c)
fs = eegEC.ALLEEG.srate; % fs = 250
selectedChannels = {'TP7', 'TP8', 'Oz', 'Fz'};
channelsEC = getChannelIndices(eegEC.ALLEEG.chanlocs, selectedChannels);
channelsEO = getChannelIndices(eegEO.ALLEEG.chanlocs, selectedChannels);

% Log-log spectra -----------
win = hamming(2*fs); % Overlapping window

% TP7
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

% TP8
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

% Oz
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

% Fz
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

% Group the 4 PSD vectors for EC and EO
pxx_ec_all = {pxx_ec_tp7, pxx_ec_tp8, pxx_ec_oz, pxx_ec_fz};
pxx_eo_all = {pxx_eo_tp7, pxx_eo_tp8, pxx_eo_oz, pxx_eo_fz};

nCh = numel(selectedChannels);

b_ec = zeros(1, nCh);   % Offset EC
chi_ec = zeros(1, nCh); % Slope EC
R2_ec = zeros(1, nCh);  % R2 EC

b_eo = zeros(1, nCh);   % Offset EO
chi_eo = zeros(1, nCh); % Slope EO
R2_eo = zeros(1, nCh);  % R2 EO

% Store residuals separately for each electrode
res_ec = cell(1, nCh);
res_eo = cell(1, nCh);

% Specify the frequency range, excluding alpha
idx = (f >= 2 & f <= 40) & ~(f >= 8 & f <= 13);
x = log10(f(idx));

for k = 1:nCh

    % --- EC fit ---
    y_ec = log10(pxx_ec_all{k}(idx));
    p_ec = polyfit(x, y_ec, 1);

    chi_ec(k) = -p_ec(1);
    b_ec(k) = p_ec(2);

    res_ec{k} = y_ec - polyval(p_ec, x);

    R2_ec(k) = 1 - sum(res_ec{k}.^2) / ...
        sum((y_ec - mean(y_ec)).^2);

    % --- EO fit ---
    y_eo = log10(pxx_eo_all{k}(idx));
    p_eo = polyfit(x, y_eo, 1);

    chi_eo(k) = -p_eo(1);
    b_eo(k) = p_eo(2);

    res_eo{k} = y_eo - polyval(p_eo, x);

    R2_eo(k) = 1 - sum(res_eo{k}.^2) / ...
        sum((y_eo - mean(y_eo)).^2);

    fprintf('%-4s | EC: b = %7.4f, chi = %6.4f, R2 = %6.4f | EO: b = %7.4f, chi = %6.4f, R2 = %6.4f\n', ...
        selectedChannels{k}, ...
        b_ec(k), chi_ec(k), R2_ec(k), ...
        b_eo(k), chi_eo(k), R2_eo(k));
end

% Residual plots
figure;

for k = 1:nCh

    subplot(2, 2, k)

    semilogx(10.^x, res_ec{k}, '.-')
    hold on
    semilogx(10.^x, res_eo{k}, '.-')

    yline(0, 'k--', 'HandleVisibility', 'off')
    ylim([-1, 1.1])
    xlim([2 40])
    xticks([2 5 10 20 40])
    hold off

    title(sprintf('Residuals - %s', selectedChannels{k}))
    xlabel('Frequency (Hz, log scale)')
    ylabel('Log_{10} PSD Residual')

    legend(sprintf('EC (R^2 = %.2f)', R2_ec(k)), ...
           sprintf('EO (R^2 = %.2f)', R2_eo(k)), ...
           'Location', 'northwest')
    grid on
end

sgtitle('Linear Regression Aperiodic Fit Residuals')

% d) Absolute power calculation 
bands = [4 8; 8 13; 13 30]; % Theta, Alpha, Beta
names = {'Theta', 'Alpha', 'Beta'};

for k = 1:numel(selectedChannels)
p_ec = pxx_ec_all{k};
p_eo = pxx_eo_all{k};

% Fitted 1/f curve: 10^(b - chi * log10(f))
ap_ec = 10.^(b_ec(k) - chi_ec(k) * log10(f));
ap_eo = 10.^(b_eo(k) - chi_eo(k) * log10(f));
% Substract the aperiodic component
sub_ec = max(p_ec - ap_ec, 0);
sub_eo = max(p_eo - ap_eo, 0);

fprintf('\n--- %s ---\n', selectedChannels{k});
for m = 1:3
idx = (f >= bands(m, 1) & f <= bands(m, 2));

raw_ec = trapz(f(idx), p_ec(idx)); % Raw band power
raw_eo = trapz(f(idx), p_eo(idx));
c_ec = trapz(f(idx), sub_ec(idx)); % Corrected bandpower
c_eo = trapz(f(idx), sub_eo(idx));

fprintf('%-5s | EC raw->sub: %6.3f -> %6.3f | EO raw->sub: %6.3f -> %6.3f | d(EC-EO) raw=%+6.3f, sub=%+6.3f\n', ...
names{m}, raw_ec, c_ec, raw_eo, c_eo, raw_ec - raw_eo, c_ec - c_eo);
end
end

% Helper function
function idx = getChannelIndices(chanlocs, targetLabels)
allLabels = strtrim({chanlocs.labels});
idx = zeros(1, numel(targetLabels));
for k = 1:numel(targetLabels)
idx(k) = find(strcmpi(allLabels, targetLabels{k}), 1);
end
end

%% Part (d)

% Quantifying vigilance
%{ 
Selected channels are O2,Oz and F3,F4. 
Ratio of alpha/delta+theta+alpha was used to quantify vigilance.
%}

fs = 250;                 % Sampling rate (Hz)
win = 3 * fs;             % 3-second window in samples
step = win;               % Non-overlapping 3-second steps
vigilanceChannels = {'O2', 'Oz', 'F3', 'F4'};

nEpochs = floor(min(size(eegEC.ALLEEG.data, 2), size(eegEO.ALLEEG.data, 2)) / step);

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


%% Part (e) - Functional connectivity

% -----A) PLotting connectivity matrices-----
fs = eegEC.ALLEEG.srate;

dataEC = double(eegEC.ALLEEG.data);
dataEO = double(eegEO.ALLEEG.data);

nCh = size(dataEC, 1);

segmentLength = 20; 
winFC = segmentLength * fs;
stepFC = winFC;

nSegments = 4;
maxLag = round(0.1 * fs); % 100 ms

FC_EC = zeros(nCh, nCh, nSegments);
FC_EO = zeros(nCh, nCh, nSegments);


for k = 1:nSegments

    % Extract current segment
    idx = (k-1)*stepFC + (1:winFC);
    segEC = dataEC(:, idx);
    segEO = dataEO(:, idx);

    for i = 1:nCh
        for j = i:nCh

            % Normalized cross-correlation (EC)
            rEC = xcorr(segEC(i,:) - mean(segEC(i,:)), ...
                        segEC(j,:) - mean(segEC(j,:)), ...
                        maxLag, 'normalized');

            % Normalized cross-correlation (EO)
            rEO = xcorr(segEO(i,:) - mean(segEO(i,:)), ...
                        segEO(j,:) - mean(segEO(j,:)), ...
                        maxLag, 'normalized');

            % Maximum absolute cross-correlation
            FC_EC(i,j,k) = max(abs(rEC));
            FC_EO(i,j,k) = max(abs(rEO));

            % Symmetric matrix
            FC_EC(j,i,k) = FC_EC(i,j,k);
            FC_EO(j,i,k) = FC_EO(i,j,k);

        end
    end
end

% Plot the connectivity matrix
figure;

for k = 1:nSegments

    subplot(2, nSegments, k)
    imagesc(FC_EC(:,:,k), [0 1])
    axis square
    colorbar
    title(sprintf('EC: %d-%d s', ...
        (k-1)*segmentLength, k*segmentLength))
    xlabel('Electrode Index')
    ylabel('Electrode Index')
    

    subplot(2, nSegments, k+nSegments)
    imagesc(FC_EO(:,:,k), [0 1])
    axis square
    colorbar
    title(sprintf('EO: %d-%d s', ...
        (k-1)*segmentLength, k*segmentLength))
    xlabel('Electrode Index')
    ylabel('Electrode Index')
    
    

end

colormap(parula)
sgtitle('Functional Connectivity Matrices')


% -----B) Scatter plot of the correlation matric against Euc. distance-----
LocalizerData = load ('sub-032304.mat');

channels = LocalizerData.Channel;

% Extract and clean localizer channel names
coordLabels = string({channels.Name});
coordLabels = upper(regexprep(coordLabels, '^.*_', ''));

eegLabels = upper(string({eegEC.ALLEEG.chanlocs.labels}));
[found, idx] = ismember(eegLabels, coordLabels);

%{
% Display unmatched electrodes
disp('Unmatched electrodes:')
disp(eegLabels(~found))
assert(all(found), 'Some electrodes were not found');
%}

% Extract Cartesian coordinates
coords = reshape([channels.Loc], 3, [])';
coords = coords(idx, :);

% Calculate Euclidean distance matrix
D = squareform(pdist(coords, 'euclidean'));

% Average connectivity across the four segments
meanFC_EC = mean(FC_EC, 3);
meanFC_EO = mean(FC_EO, 3);

% Exclude self-correlations and duplicate pairs (Diagonal)
mask = triu(true(nCh), 1);

distances = D(mask);
corrEC = meanFC_EC(mask);
corrEO = meanFC_EO(mask);

% Plot the matrix
figure

subplot(1,2,1)
scatter(distances, corrEC, 15, 'filled')
xlabel('Euclidean Distance')
ylabel('Maximum Absolute Cross-Correlation')
title('Eyes Closed')
ylim([0 1])
grid on


subplot(1,2,2)
scatter(distances, corrEO, 15, 'filled')
xlabel('Euclidean Distance')
ylabel('Maximum Absolute Cross-Correlation')
title('Eyes Open')
ylim([0 1])
grid on

sgtitle('Functional Connectivity vs. Electrode Distance')

rhoEC = corr(distances, corrEC, 'Type', 'Spearman');
rhoEO = corr(distances, corrEO, 'Type', 'Spearman');
fprintf('spearman rho EC = %s (%.4f)\n',rhoEC);
fprintf('spearman rho EO = %s (%.4f)\n',rhoEO);

%% -----C) Uniqueness of each channel-----
nCh = size(FC_EC, 1);

% Average functional connectivity across the four segments
meanFC_EC = mean(FC_EC, 3);
meanFC_EO = mean(FC_EO, 3);

% Calculate normalized node strength
% Exclude self-correlations and normalize by N-1
strengthEC = (sum(meanFC_EC, 2) - diag(meanFC_EC))/(nCh - 1);
strengthEO = (sum(meanFC_EO, 2) - diag(meanFC_EO))/(nCh - 1);

% Calculate channel uniqueness
uniqueEC = 1 - strengthEC;
uniqueEO = 1 - strengthEO;

% Topographic maps
figure('Position', [100, 100,700, 600]);

% Node strength - Eyes Closed
subplot(2,2,1)
topoplot(strengthEC, eegEC.ALLEEG.chanlocs, ...
    'electrodes', 'on', 'maplimits', [0 1])
colorbar
title('Node Strength - EC')

% Node strength - Eyes Open
subplot(2,2,2)
topoplot(strengthEO, eegEO.ALLEEG.chanlocs, ...
    'electrodes', 'on', 'maplimits', [0 1])
colorbar
title('Node Strength - EO')

% Channel uniqueness - Eyes Closed
subplot(2,2,3)
topoplot(uniqueEC, eegEC.ALLEEG.chanlocs, ...
    'electrodes', 'on', 'maplimits', [0 1])
colorbar
title('Channel Uniqueness - EC')

% Channel uniqueness - Eyes Open
subplot(2,2,4)
topoplot(uniqueEO, eegEO.ALLEEG.chanlocs, ...
    'electrodes', 'on', 'maplimits', [0 1])
colorbar
title('Channel Uniqueness - EO')

colormap(parula)
sgtitle({'Topographic Maps of Channel Connectivity and Uniqueness'}, ...
    'FontSize', 13, 'FontWeight', 'bold');

% Identify the most and least unique electrodes
[maxEC, idxMaxEC] = max(uniqueEC);
[minEC, idxMinEC] = min(uniqueEC);

[maxEO, idxMaxEO] = max(uniqueEO);
[minEO, idxMinEO] = min(uniqueEO);

labelsEC = {eegEC.ALLEEG.chanlocs.labels};
labelsEO = {eegEO.ALLEEG.chanlocs.labels};

fprintf('Most unique EC: %s (%.4f)\n', labelsEC{idxMaxEC}, maxEC);
fprintf('Most unique EO: %s (%.4f)\n', labelsEO{idxMaxEO}, maxEO);


%% -----D)PCA-----

% Perform PCA on the entire EEG recordings
% Rows = time samples, columns = electrodes

[coeffEC, scoreEC, latentEC, ~, explainedEC] = ...
    pca(dataEC');

[coeffEO, scoreEO, latentEO, ~, explainedEO] = ...
    pca(dataEO');

% Calculate cumulative explained variance
cumEC = cumsum(explainedEC);
cumEO = cumsum(explainedEO);

% Number of components explaining at least 90% of variance
n90EC = find(cumEC >= 90, 1);
n90EO = find(cumEO >= 90, 1);

% Number of components explaining at least 95% of variance
n95EC = find(cumEC >= 95, 1);
n95EO = find(cumEO >= 95, 1);

% Display results
fprintf('\n PCA Results \n');
fprintf('Total number of electrodes: %d\n', nCh);

fprintf('EC - 90%% variance: %d components\n', n90EC);
fprintf('EC - 95%% variance: %d components\n', n95EC);

fprintf('EO - 90%% variance: %d components\n', n90EO);
fprintf('EO - 95%% variance: %d components\n', n95EO);

% Plot cumulative explained variance
figure

plot(1:numel(cumEC), cumEC, '-o', 'LineWidth', 1.5)
hold on

plot(1:numel(cumEO), cumEO, '-s', 'LineWidth', 1.5)

% Variance thresholds
yline(90, '--k', '90%', 'HandleVisibility', 'off')
yline(95, '--k', '95%', 'HandleVisibility', 'off')

xlabel('Number of Principal Components')
ylabel('Cumulative Explained Variance (%)')
title('PCA - Cumulative Explained Variance')

legend('EC', 'EO', 'Location', 'southeast')

xlim([1 nCh])
ylim([0 105])
grid on
hold off

% Calculate percentage dimensionality reduction
reduction90EC = (1 - n90EC/nCh)*100;
reduction90EO = (1 - n90EO/nCh)*100;

reduction95EC = (1 - n95EC/nCh)*100;
reduction95EO = (1 - n95EO/nCh)*100;

fprintf('\n Dimensionality Reduction \n');

fprintf('EC (90%%): %.2f%%\n', reduction90EC);
fprintf('EO (90%%): %.2f%%\n', reduction90EO);

fprintf('EC (95%%): %.2f%%\n', reduction95EC);
fprintf('EO (95%%): %.2f%%\n', reduction95EO);

% Uniqueness compare
fprintf('\n Mean Channel Uniqueness \n');

fprintf('EC: %.4f\n', mean(uniqueEC));
fprintf('EO: %.4f\n', mean(uniqueEO));