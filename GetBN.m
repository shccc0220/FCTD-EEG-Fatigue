%% Precompute brain networks for Dataset 1 and Dataset 2
% This script builds three trial-level brain-network representations:
%   1. PLV: phase-locking value
%   2. COV: covariance matrix
%   3. CAU: Liang-Kleeman information flow
%
% Inputs:
%   Dataset1.mat          with variable DataALL
%   Dataset2_fatigue.mat  with variable EEG_Subject
%
% Outputs:
%   Features_Dataset1.mat with Fea.PLV, Fea.Cov, Fea.Cau
%   Features_Dataset2.mat with Fea.PLV, Fea.Cov, Fea.Cau

clc; clear;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), 'FUNCTION')));

%% Dataset 1: 12 subjects
load("Dataset1.mat");

% DataALL: 1 x 12 cell array.
% Each subject is channel x time x trial: 30 x 1000 x 600.
% The first 300 trials and last 300 trials correspond to the two classes.
d1 = designfilt('bandpassiir', 'FilterOrder', 4, 'HalfPowerFrequency1', 0.5, 'HalfPowerFrequency2', 4,  'SampleRate', 1000);
d2 = designfilt('bandpassiir', 'FilterOrder', 4, 'HalfPowerFrequency1', 4,   'HalfPowerFrequency2', 8,  'SampleRate', 1000);
d3 = designfilt('bandpassiir', 'FilterOrder', 4, 'HalfPowerFrequency1', 8,   'HalfPowerFrequency2', 12, 'SampleRate', 1000);
d4 = designfilt('bandpassiir', 'FilterOrder', 4, 'HalfPowerFrequency1', 12,  'HalfPowerFrequency2', 30, 'SampleRate', 1000);
d5 = designfilt('bandpassiir', 'FilterOrder', 4, 'HalfPowerFrequency1', 30,  'HalfPowerFrequency2', 45, 'SampleRate', 1000);

Fea.PLV = cell(1, 12);
Fea.Cov = cell(1, 12);
Fea.Cau = cell(1, 12);

for sub = 1:12
    fprintf('Dataset 1 | Subject %d/12\n', sub);

    data_cat = DataALL{1, sub};       % 30 x 1000 x 600
    data = permute(data_cat, [2 1 3]); % 1000 x 30 x 600

    data_fil = zeros(1000, 30, 5, 600);
    for i = 1:600
        data_fil(:,:,1,i) = filtfilt(d1, data(:,:,i));
        data_fil(:,:,2,i) = filtfilt(d2, data(:,:,i));
        data_fil(:,:,3,i) = filtfilt(d3, data(:,:,i));
        data_fil(:,:,4,i) = filtfilt(d4, data(:,:,i));
        data_fil(:,:,5,i) = filtfilt(d5, data(:,:,i));
    end

    plvnet_all = zeros(600, 5, 30, 30);
    covnet_all = zeros(600, 5, 30, 30);
    Causnet_all = zeros(600, 5, 30, 30);

    parfor i = 1:600
        for j = 1:5
            data_trial = squeeze(data_fil(:,:,j,i)); % time x channel

            plvnet_all(i,j,:,:) = pn_eegPLV(data_trial');
            covnet_all(i,j,:,:) = cov(data_trial);
            Causnet_all(i,j,:,:) = LiangMulti(data_trial);
        end
    end

    Fea.PLV{1, sub} = plvnet_all;
    Fea.Cov{1, sub} = covnet_all;
    Fea.Cau{1, sub} = Causnet_all;
end

save('Features_Dataset1.mat', 'Fea', '-v7.3');

%% Dataset 2: 11 subjects
clearvars

load("Dataset2_fatigue.mat");

% EEG_Subject: 1 x 11 cell array.
% Each subject is trial x channel x time, with balanced class labels.
Fea.PLV = cell(1, 11);
Fea.Cov = cell(1, 11);
Fea.Cau = cell(1, 11);

% Band-pass filters for the released Dataset 2 signal sampling rate.
d1 = designfilt('bandpassiir', 'FilterOrder', 4, 'HalfPowerFrequency1', 0.5, 'HalfPowerFrequency2', 4,  'SampleRate', 128);
d2 = designfilt('bandpassiir', 'FilterOrder', 4, 'HalfPowerFrequency1', 4,   'HalfPowerFrequency2', 8,  'SampleRate', 128);
d3 = designfilt('bandpassiir', 'FilterOrder', 4, 'HalfPowerFrequency1', 8,   'HalfPowerFrequency2', 12, 'SampleRate', 128);
d4 = designfilt('bandpassiir', 'FilterOrder', 4, 'HalfPowerFrequency1', 12,  'HalfPowerFrequency2', 30, 'SampleRate', 128);
d5 = designfilt('bandpassiir', 'FilterOrder', 4, 'HalfPowerFrequency1', 30,  'HalfPowerFrequency2', 45, 'SampleRate', 128);

for sub = 1:11
    fprintf('Dataset 2 | Subject %d/11\n', sub);

    data_cat = EEG_Subject{1, sub}; % trial x channel x time
    numTrial = size(data_cat, 1);
    numChannel = size(data_cat, 2);
    numTime = size(data_cat, 3);

    data = permute(data_cat, [3 2 1]); % time x channel x trial

    data_fil = zeros(numTime, numChannel, 5, numTrial);
    for i = 1:numTrial
        data_fil(:,:,1,i) = filtfilt(d1, data(:,:,i));
        data_fil(:,:,2,i) = filtfilt(d2, data(:,:,i));
        data_fil(:,:,3,i) = filtfilt(d3, data(:,:,i));
        data_fil(:,:,4,i) = filtfilt(d4, data(:,:,i));
        data_fil(:,:,5,i) = filtfilt(d5, data(:,:,i));
    end

    plvnet_all = zeros(numTrial, 5, 30, 30);
    covnet_all = zeros(numTrial, 5, 30, 30);
    Causnet_all = zeros(numTrial, 5, 30, 30);

    parfor i = 1:size(data_fil, 4)
        for j = 1:5
            data_trial = squeeze(data_fil(:,:,j,i)); % time x channel

            plvnet_all(i,j,:,:) = pn_eegPLV(data_trial');
            covnet_all(i,j,:,:) = cov(data_trial);
            Causnet_all(i,j,:,:) = LiangMulti(data_trial);
        end
    end

    Fea.PLV{1, sub} = plvnet_all;
    Fea.Cov{1, sub} = covnet_all;
    Fea.Cau{1, sub} = Causnet_all;
end

save('Features_Dataset2.mat', 'Fea', '-v7.3');
