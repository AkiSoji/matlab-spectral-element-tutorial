function F_now = source(t, X, Y)
% SOURCE  Evaluate the point-source load vector at time t.
%
%   F_now = source(t, X, Y)
%
%   Inputs:
%     t  : current time
%     X  : global nodal x-coordinates (column or row vector)
%     Y  : global nodal y-coordinates (column or row vector)
%
%   Output:
%     F_now : global load vector (Ng x 1) equal to the spatial source
%             indicator times the Ricker wavelet amplitude at time t.

% Ensure column vectors
X = X(:);
Y = Y(:);
% Check that X and Y have the same number of global node coordinates
if numel(X) ~= numel(Y)
    error('X and Y must contain the same number of global node coordinates');
end
% Point-source location (assumed to coincide with a GLL node)
source_position = [0.5, 0.5];
% Distance from every node to the source position
distance = hypot(X - source_position(1), ...
                 Y - source_position(2));
% Closest node to the source and its distance
[min_distance, sourceNode] = min(distance);
% Tolerance scaled by coordinate magnitude
tol = 1e-10 * max([1; abs(X); abs(Y)]);
% Ensure the source lies exactly on an existing GLL node
if min_distance > tol
    error('Source position is not on an existing GLL node');
end
% Spatial source indicator: 1 at the source node, 0 elsewhere
source_space = zeros(numel(X), 1);
source_space(sourceNode) = 1;
% Ricker wavelet parameters
f0 = 10;              % Dominant frequency
t0 = 1.5 / f0;        % Time shift (center of wavelet)
A = 1;                % Amplitude
% Temporal amplitude of the Ricker wavelet at time t
source_time = ricker_wavelet(t, f0, t0, A);
% Spatial load vector times the current Ricker wavelet amplitude
F_now = source_space * source_time;
end
