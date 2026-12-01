function [SleepState] = thetaEpochs(basepath, varargin)
% [SleepState] = thetaEpochs(basepath)
% Find theta and non-theta epochs using the theta ratio determined by the SleepScoreMaster
%
% Note:
%   - theta requires both theta ratio and EMG to exceed their thresholds
%   - other wake seconds with valid measurements are labeled non-theta

% F.Sharif 2020
%    =========================================================================
%  USAGE
%
%INPUT
%   [basePath]         [directory: '/whatevetPath/baseName/']
%   [manual_thres]      [bool: to manually adjust thresholds]
%
%    =========================================================================
%
%OUTPUT
%   Appends the the data to the output of SleepScoreMaster (SleepState.mat)
%   =========================================================================

% This program is free software; you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation; either version 3 of the License, or
% (at your option) any later version.

p = inputParser;
addParameter(p, 'manual_thres', false, @islogical);
parse(p, varargin{:});
manual_thres = p.Results.manual_thres;

basename = basenameFromBasepath(basepath);
sleepstatepath = fullfile(basepath, [basename, '.SleepState.states.mat']);
load(sleepstatepath, 'SleepState')

metrics = SleepState.detectorinfo.detectionparms.SleepScoreMetrics;
ththr = metrics.histsandthreshs.THthresh;
emgthr = metrics.histsandthreshs.EMGthresh;
ts = SleepState.idx.timestamps(:);

% ignoretime removes metric rows. Match timestamps to within one microsecond.
[matched, stateRows] = ismembertol(double(metrics.t_clus(:)), double(ts), 1e-6, 'DataScale', 1);
assert(all(matched) && numel(unique(stateRows)) == numel(stateRows), ...
    'Metric timestamps must map uniquely onto the state timeline.');
assert(numel(metrics.thratio) == numel(stateRows) && numel(metrics.EMG) == numel(stateRows), ...
    'Each metric timestamp must have a theta ratio and an EMG value.');
thratio = nan(size(ts));
emg = nan(size(ts));
thratio(stateRows) = metrics.thratio;
emg(stateRows) = metrics.EMG;
measured = isfinite(thratio) & isfinite(emg);
isTheta = @(thetaThreshold, emgThreshold) measured & thratio > thetaThreshold & emg > emgThreshold;

if manual_thres
    figure();
    bounds = findIntervals(isTheta(ththr, emgthr));
    theta_intervals = [ts(bounds(:, 1)), ts(bounds(:, 2))];

    ax1 = subplot(2, 1, 1);
    plot(ts, thratio)
    yline(ththr, 'color', 'w')
    axis tight
    ylabel('theta ratio')
    PlotIntervals(theta_intervals)

    ax2 = subplot(2, 1, 2);
    plot(ts, emg)
    yline(emgthr, 'color', 'w')
    axis tight
    ylabel('emg')
    xlabel('time (s)')
    PlotIntervals(theta_intervals)

    darkBackground(gcf, [0.1, 0.1, 0.1], [0.7, 0.7, 0.7])
    linkaxes([ax1, ax2], 'x');
    disp('Feel free to change "ththr" and/or emgthr then type "dbcont" to continue.')
    keyboard;
end

% Apply the final thresholds on the state timeline, leaving unmeasured bins at zero.
labels = zeros(size(ts));
labels(measured & SleepState.idx.states(:) == 1) = 9;
labels(isTheta(ththr, emgthr)) = 7;
SleepState.idx.theta_epochs.states = labels;
SleepState.idx.theta_epochs.timestamps = SleepState.idx.timestamps;
SleepState.idx.theta_epochs.statenames{7} = 'THETA';
SleepState.idx.theta_epochs.statenames{9} = 'nonTHETA';
[INT] = bz_IDXtoINT(SleepState.idx.theta_epochs);
SleepState.ints.THETA = INT.THETAstate;
SleepState.ints.nonTHETA = INT.nonTHETAstate;

% save back to original structure
save(sleepstatepath, 'SleepState');
end
