eegEC = load('EEG_EC_Group5.mat');
eegEO = load('EEG_EO_Group5.mat');

fs = 250; % Hertz
delta_pass = [0.5, 4];
theta_pass = [4, 8];
alpha_pass = [8, 15];
beta_pass = [15, 32];
gamma_pass = [32, 45];

%% Part (f)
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
log_power_change = 10*log10(P_alpha_EC ./ P_alpha_EO);

%% Plot relative reactivity
figure
topoplot(rel_react, eegEC.ALLEEG.chanlocs, 'electrodes', 'labels', 'style', 'both', 'plotrad', max([eegEC.ALLEEG.chanlocs.radius]));
c = colorbar; c.Label.String = 'Relative \alpha-reactivity';
title("Relative Eyes open-to-Eyes closed \alpha-reactivity map")

figure
topoplot(log_power_change, eegEC.ALLEEG.chanlocs, 'electrodes', 'labels', 'style', 'both', 'plotrad', max([eegEC.ALLEEG.chanlocs.radius]));
c = colorbar; c.Label.String = '\alpha-power change (dB)';
title("Log-\alpha-power change in Eyes open-to-Eyes closed states")

%% Determine how bands predict whether eyes are open or closed
win_time = 3; % Seconds
step_time = 3; % Seconds

function [P_delta, P_theta, P_alpha, P_beta, P_gamma] = windowPowerPerBand(pxx, f, delta_pass, theta_pass, alpha_pass, beta_pass, gamma_pass)
    deltaBins = (f >= delta_pass(1)) & (f <= delta_pass(2));
    P_delta = trapz(f(deltaBins), pxx(deltaBins, :), 1);

    thetaBins = (f >= theta_pass(1)) & (f <= theta_pass(2));
    P_theta = trapz(f(thetaBins), pxx(thetaBins, :), 1);

    alphaBins = (f >= alpha_pass(1)) & (f <= alpha_pass(2));
    P_alpha = trapz(f(alphaBins), pxx(alphaBins, :), 1);

    betaBins = (f >= beta_pass(1)) & (f <= beta_pass(2));
    P_beta = trapz(f(betaBins), pxx(betaBins, :), 1);

    gammaBins = (f >= gamma_pass(1)) & (f <= gamma_pass(2));
    P_gamma = trapz(f(gammaBins), pxx(gammaBins, :), 1);
end

function [featMat, meta] = extractWindowFeatures(x, fs, win_time, step_time, labelEO, delta_pass, theta_pass, alpha_pass, beta_pass, gamma_pass)
    x = double(x);
    if size(x, 1) < size(x, 2)
        x = x.'; % Convert [channels x samples] -> [samples x channels]
    end

    win_len = round(win_time * fs);
    step_len = round(step_time * fs);
    [N_max, ~] = size(x);

    if N_max < win_len
        error('Signal length (%d samples) is shorter than one window (%d samples).', N_max, win_len);
    end

    n_win = floor((N_max - win_len) / step_len) + 1;
    featMat = zeros(n_win, 6);
    meta.winStartSample = zeros(n_win, 1);

    for w = 1:n_win
        idxStart = (w - 1) * step_len + 1;
        idxEnd = idxStart + win_len - 1;
        seg = x(idxStart:idxEnd, :);

        [pxx, f] = pwelch(seg, hamming(win_len), [], [], fs);
        [pD, pT, pA, pB, pG] = windowPowerPerBand(pxx, f, delta_pass, theta_pass, alpha_pass, beta_pass, gamma_pass);

        featMat(w, :) = [mean(pD), mean(pT), mean(pA), mean(pB), mean(pG), labelEO];
        meta.winStartSample(w) = idxStart;
    end
end

fs_eo = eegEO.ALLEEG.srate;
fs_ec = eegEC.ALLEEG.srate;
[featEO, metaEO] = extractWindowFeatures(eegEO.ALLEEG.data, fs_eo, win_time, step_time, 1, delta_pass, theta_pass, alpha_pass, beta_pass, gamma_pass);
[featEC, metaEC] = extractWindowFeatures(eegEC.ALLEEG.data, fs_ec, win_time, step_time, 0, delta_pass, theta_pass, alpha_pass, beta_pass, gamma_pass);

dataMat = [featEO; featEC];
X = dataMat(:, 1:5);
X_log = 10*log10(X + eps);
y = dataMat(:, 6);
groupID = [ones(size(featEO, 1), 1); 2 * ones(size(featEC, 1), 1)];

bandNames = {'Delta', 'Theta', 'Alpha', 'Beta', 'Gamma'};
nBands = numel(bandNames);
k = 5;
cv = cvpartition(y, 'KFold', k);

acc = zeros(nBands, 1);
auc = zeros(nBands, 1);
meanDiff_dB = zeros(nBands, 1);
cohens_d = zeros(nBands, 1);

for b = 1:nBands
    xb = X_log(:, b);
    oofProb = zeros(numel(y), 1);

    % Effect size between EC (y == 0) and EO (y == 1) in log-power (dB)
    xEC = xb(y == 0);
    xEO = xb(y == 1);
    meanDiff_dB(b) = mean(xEC) - mean(xEO);

    nEC = numel(xEC);
    nEO = numel(xEO);
    sPooled = sqrt(((nEC - 1)*var(xEC, 0) + (nEO - 1)*var(xEO, 0)) / (nEC + nEO - 2));
    cohens_d(b) = (mean(xEC) - mean(xEO)) / max(sPooled, eps);

    for fIdx = 1:k
        tr = training(cv, fIdx);
        te = test(cv, fIdx);
        mu = mean(xb(tr));
        sd = max(std(xb(tr)), eps);
        xTr = (xb(tr) - mu) / sd;
        xTe = (xb(te) - mu) / sd;
        mdl = fitglm(xTr, y(tr), 'Distribution', 'binomial');
        oofProb(te) = predict(mdl, xTe);
    end

    pred = oofProb >= 0.5;
    acc(b) = mean(pred == y);
    [~, ~, ~, auc(b)] = perfcurve(y, oofProb, 1);
end

results = table(bandNames.', acc, auc, meanDiff_dB, cohens_d, ...
    'VariableNames', {'Band', 'CV_Accuracy', 'CV_AUC', 'EC_minus_EO_dB', 'Cohens_d'});
results = sortrows(results, 'CV_AUC', 'descend');
disp(results);