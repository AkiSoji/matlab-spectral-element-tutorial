function r = ricker_wavelet(t, f0, t0, A)
% RICKER_WAVELET  Evaluate a Ricker (Mexican-hat) wavelet.
%
%   r = ricker_wavelet(t, f0, t0, A)
%
%   Inputs:
%     t  : time (or space) samples
%     f0 : peak (dominant) frequency
%     t0 : time shift (center of the wavelet)
%     A  : amplitude scaling factor
%
%   Output:
%     r  : wavelet values, same size as t

% Scaled time variable
tau = pi * f0 * (t - t0);
% Ricker wavelet: A * (1 - 2*tau^2) * exp(-tau^2)
r = A * (1 - 2 * tau.^2) .* exp(-tau.^2);
end