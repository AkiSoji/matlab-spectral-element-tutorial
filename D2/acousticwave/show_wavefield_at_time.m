function show_wavefield_at_time(X, Y, conn, snapshots, times, targetTime)
% SHOW_WAVEFIELD_AT_TIME  Display the snapshot closest to targetTime.
%
%   show_wavefield_at_time(X, Y, conn, snapshots, times, targetTime)
%
%   Inputs:
%     X, Y       : global nodal coordinates (Ng x 1)
%     conn       : element connectivity matrix (Ne x nloc)
%     snapshots  : pressure fields at saved times (Ng x numFrames)
%     times      : corresponding time values (numFrames x 1)
%     targetTime : desired time (scalar within [min(times), max(times)])

% Ensure column vectors
X = X(:);
Y = Y(:);
times = times(:);
% Validate saved time values
if isempty(times) || numel(times) ~= size(snapshots, 2)
    error('Saved times do not match the number of snapshots, or no snapshots exist');
end
% Validate targetTime
if ~isscalar(targetTime) || ~isfinite(targetTime) || ...
        targetTime < min(times) || targetTime > max(times)
    error('targetTime must be a finite scalar within the range of saved times');
end
% Find the snapshot closest to the requested time
[~, k] = min(abs(times - targetTime));
pressure = snapshots(:, k);
% Number of nodes per direction within each element
n = round(sqrt(size(conn, 2)));
if n * n ~= size(conn, 2)
    error('Number of nodes per element must be a perfect square');
end
% Create a separate figure for the snapshot
fig = figure;
ax = axes('Parent', fig);
hold(ax, 'on');
for e = 1:size(conn, 1)
    idx = conn(e, :);

    xe = reshape(X(idx), n, n);
    ye = reshape(Y(idx), n, n);
    pe = reshape(pressure(idx), n, n);

    surf(ax, xe, ye, zeros(n, n), pe, ...
         'FaceColor', 'interp', ...
         'EdgeColor', 'none');
end
view(ax, 2);
axis(ax, 'equal');
axis(ax, 'tight');
xlabel(ax, 'x');
ylabel(ax, 'y');
cb = colorbar(ax);
cb.Label.String = 'Pressure';
% Symmetric color range about zero
amplitude = max(abs(pressure));
if amplitude == 0
    amplitude = 1;
end
caxis(ax, [-amplitude, amplitude]);
title(ax, sprintf('Pressure field snapshot: t = %.6g', times(k)));
% Report the requested time and the actually displayed time
fprintf('Requested time %.6g, displayed time %.6g\n', ...
        targetTime, times(k));
end