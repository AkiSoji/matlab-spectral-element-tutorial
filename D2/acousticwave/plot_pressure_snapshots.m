function plot_pressure_snapshots(X, Y, conn, snapshots, times)
% PLOT_PRESSURE_SNAPSHOTS  Animate pressure-field snapshots over time.
%
%   plot_pressure_snapshots(X, Y, conn, snapshots, times)
%
%   Inputs:
%     X, Y      : global nodal coordinates (Ng x 1)
%     conn      : element connectivity matrix (Ne x nloc),
%                 row e lists global node indices of element e
%     snapshots : pressure fields at saved times (Ng x numFrames)
%     times     : corresponding time values (numFrames x 1)

% Ensure column vectors
X = X(:);
Y = Y(:);
times = times(:);
% Number of elements, local nodes per element, and nodes per direction
Ne = size(conn, 1);
nloc = size(conn, 2);
n = round(sqrt(nloc));       % Number of nodes per direction
numFrames = size(snapshots, 2);
% Validate input dimensions
if n * n ~= nloc
    error('Number of nodes per element must be a perfect square');
end
if numel(X) ~= numel(Y) || size(snapshots, 1) ~= numel(X)
    error('Number of node coordinates does not match rows of snapshots');
end
if numel(times) ~= numFrames || numFrames == 0
    error('Length of times must match number of snapshots and be non-empty');
end
if any(~isfinite(snapshots(:)))
    error('Pressure data contains NaN or Inf; check the numerical solution');
end
%Create figure
fig = figure;
ax = axes('Parent', fig);
hold(ax, 'on');
% One graphics object per element
h = gobjects(Ne, 1);
%Plot the initial snapshot
for e = 1:Ne
    idx = conn(e, :);
    % Restore 2D node layout within the element
    xe = reshape(X(idx), n, n);
    ye = reshape(Y(idx), n, n);
    pe = reshape(snapshots(idx, 1), n, n);
    % Height is fixed at zero; pressure is shown by color
    h(e) = surf(ax, xe, ye, zeros(n, n), pe, ...
                'EdgeColor', 'none', ...
                'FaceColor', 'interp');
end
view(ax, 2);
axis(ax, 'equal');
axis(ax, 'tight');
xlabel(ax, 'x');
ylabel(ax, 'y');
cb = colorbar(ax);
cb.Label.String = 'Pressure';
% Use the same color range for all snapshots for easy comparison
colorLimit = max(abs(snapshots(:)));
if colorLimit == 0
    colorLimit = 1;
end
caxis(ax, [-colorLimit, colorLimit]);
%Update pressure colors frame by frame
for k = 1:numFrames
    % Stop playback if the figure window is closed
    if ~isgraphics(fig)
        return;
    end
    for e = 1:Ne
        idx = conn(e, :);
        pe = reshape(snapshots(idx, k), n, n);
        set(h(e), 'CData', pe);
    end
    title(ax, sprintf('Pressure field: t = %.4f', times(k)));
    drawnow;
    pause(0.03);    % Playback interval per frame (adjust as needed)
end
end