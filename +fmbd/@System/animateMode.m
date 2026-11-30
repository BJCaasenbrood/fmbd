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
    % each frame only moves their matrix. Colours as in plotMode: the node
    % displacement at the peak of the mode, fixed while the shape moves.
    cla;
    [C, largest] = modeColors(s, x, a, v, V0);
    [V, M] = bodyGeometry(s, x, size(x.nu, 2), 1);
    h = drawBodies(s.Bodies, V, C, M);
    colormap(gca, turbo);
    clim([0, largest]);
    cb = colorbar;
    cb.Label.String = 'displacement (at the peak)';
    axis manual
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
        [V, M] = bodyGeometry(s, s.perturb(x, a*sin(2*pi*opts.Rate*c)*v), 1, 1);
        setVertices(h, V, M);
    end
end
