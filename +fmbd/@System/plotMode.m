function h = plotMode(s, x, v, opts)
%PLOTMODE Draw a mode shape, coloured by the displacement of the nodes.
%   s.plotMode(x0, v) with x0 and v = V(:,k) from modes.
%   Options: Amplitude (largest node displacement, default 0.05), Title,
%   Color (default true: colour by displacement; false: one colour per body).
    arguments
        s
        x struct
        v (:,1) double
        opts.Amplitude (1,1) double {mustBePositive} = 0.05
        opts.Title = []
        opts.Color (1,1) logical = true
    end
    [x, a, V0] = modeScale(s, x, v, opts.Amplitude);
    nb = numel(s.Bodies);
    xm = s.perturb(x, a*v);
    V = arrayfun(@(i) vertices(s, i, xm, 1, 1), 1:nb, 'UniformOutput', false);

    % colour: displacement of each node from x0 (point masses stay grey)
    if opts.Color
        [C, largest] = modeColors(s, x, a, v, V0);
        h = drawBodies(s.Bodies, V, C);
        colormap(gca, turbo);
        clim([0, largest]);
        cb = colorbar;
        cb.Label.String = 'displacement';
    else
        h = drawBodies(s.Bodies, V, num2cell(lines(nb), 2)');
    end

    if ~isempty(opts.Title), title(opts.Title); end
    if nargout == 0, clear h, end
end
