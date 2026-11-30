function animateMode(s, x, v, opts)
%ANIMATEMODE Animate a mode shape in slow motion.
%   s.animateMode(x0, v) with x0 and v = V(:,k) from modes.
%   Options: Amplitude (default 0.05), Frequency (Hz, for the title),
%   Rate (cycles per second, default 1), Duration (s, default 3), Title.
    arguments
        s
        x struct
        v (:,1) double
        opts.Amplitude (1,1) double {mustBePositive} = 0.05
        opts.Frequency double = []
        opts.Rate (1,1) double {mustBePositive} = 1
        opts.Duration (1,1) double {mustBePositive} = 3
        opts.Title = []
    end

    % scale the mode shape to the desired amplitude
    [x, a, V0] = modeScale(s, x, v, opts.Amplitude);

    % plot the initial configuration; rigid bodies in their own frame, so
    % each frame only moves their matrix. Colours as in plotMode, from the
    % node displacement at the peak of the mode (the colour data).
    cla;
    [C, largest] = modeColors(s, x, a, v, V0);
    [V, M] = bodyGeometry(s, x, size(x.nu, 2), 1);
    h = drawBodies(s.Bodies, V, C, M);
    ax = gca;
    colormap(ax, turbo);
    clim(ax, [0, largest]);
    cb = colorbar(ax);
    cb.Label.String = 'displacement';
    axis manual

    % live colours without new colour data: the displacement is |sin| times
    % the peak, so stretch the colour limits by 1/|sin| instead. The
    % colorbar keeps its labels (true displacements); only its tick
    % positions follow the stretch, so it looks fixed.
    ticks = cb.Ticks;
    cb.TickLabels = compose('%.3g', ticks);
    ttl = char(opts.Title);

    % play the animation
    if ~isempty(opts.Frequency)
        ft = sprintf('%.1f Hz (%.0fx slow motion)', opts.Frequency, opts.Frequency/opts.Rate);
        if opts.Frequency <= 0, ft = 'rigid-body / mechanism mode'; end
        if isempty(ttl), ttl = ft; else, ttl = [ttl ': ' ft]; end
    end

    if ~isempty(ttl), title(ttl); end

    playback(h, opts.Duration, @(c) frame(c));

    % move the bodies to the mode at phase 2 pi Rate c
    function frame(c)
        phase = sin(2*pi*opts.Rate*c);
        [V, M] = bodyGeometry(s, s.perturb(x, a*phase*v), 1, 1);
        setVertices(h, V, M);
        stretch = 1/max(abs(phase), 1e-3); % near the rest position: all dark
        clim(ax, [0, largest*stretch]);
        cb.Ticks = ticks*stretch;
    end
end
