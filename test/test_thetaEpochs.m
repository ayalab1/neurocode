function tests = test_thetaEpochs
tests = functiontests(localfunctions);
end

function testInternalGap(testCase)
% Seconds 13 and 14 have no metrics, including a second marked as wake.
t = (11:19)';
states = [1 1 0 1 1 3 5 1 1]';
metricTimes = [11 12 15 16 17 18 19]';
theta = [2 3 3 3 1 NaN 3]';
emg = [3 3 3 3 1 3 Inf]';
checkSession(testCase, t, states, metricTimes, theta, emg, ...
    [9 7 0 0 7 7 0 0 0]', [12 12; 15 16], [11 11]);
end

function testNoGap(testCase)
t = (1:7)';
states = [1 1 1 3 5 5 1]';
theta = [3 2 3 1 1 3 3]';
emg = [3 3 2 3 3 3 3]';
checkSession(testCase, t, states, t, theta, emg, ...
    [7 9 9 0 0 7 7]', [1 1; 6 7], [2 3]);
end

function checkSession(testCase, t, states, metricTimes, theta, emg, ...
        expectedLabels, thetaIntervals, nonThetaIntervals)
basepath = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
[~, basename] = fileparts(basepath);
filename = fullfile(basepath, [basename '.SleepState.states.mat']);
SleepState.idx.timestamps = t;
SleepState.idx.states = states;
SleepState.idx.statenames = {'WAKE', '', 'NREM', '', 'REM'};
SleepState.ints = bz_IDXtoINT(SleepState.idx);
metrics.t_clus = metricTimes;
metrics.thratio = theta;
metrics.EMG = emg;
metrics.histsandthreshs = struct('THthresh', 2, 'EMGthresh', 2);
SleepState.detectorinfo.detectionparms.SleepScoreMetrics = metrics;
save(filename, 'SleepState');

result = thetaEpochs(basepath);
saved = load(filename, 'SleepState');
verifyEqual(testCase, saved.SleepState, result);
verifyEqual(testCase, result.idx.theta_epochs.timestamps, t);
verifyEqual(testCase, result.idx.theta_epochs.states, expectedLabels);
verifyEqual(testCase, result.ints.THETA, thetaIntervals);
verifyEqual(testCase, result.ints.nonTHETA, nonThetaIntervals);
verifyEqual(testCase, rmfield(result.idx, 'theta_epochs'), SleepState.idx);
verifyEqual(testCase, rmfield(result.ints, {'THETA', 'nonTHETA'}), SleepState.ints);
end
