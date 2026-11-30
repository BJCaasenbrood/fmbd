function animate(s, t, x, opts)
%ANIMATE Play a simulation.
%   s.animate(t, x) with t, x from simulate.
%   Options: Rate (simulated seconds per second, default 1), Scale, Title.
    arguments
        s
        t (:,1) double
        x struct
        opts.Rate (1,1) double {mustBePositive} = 1
        opts.Scale (1,1) double = 1
        opts.Title (1,:) char = ''
    end

    build(s); % ensure the system is built
    nb = numel(s.Bodies); % number of bodies

    % draw the first step; rigid bodies in their own frame, so each frame
    % only moves their matrix
    cla;
    [V, M] = bodyGeometry(s, x, 1, opts.Scale);
    h = drawBodies(s.Bodies, V, num2cell(lines(nb), 2)', M);
    X = reshape(permute(x.r, [1 3 2]), 3, [])'; % all frame positions
    span = max([arrayfun(@(B) max([vecnorm(B.Xl, 2, 2); 0]), s.units), 1e-3]);
    axis(reshape([min(X, [], 1) - span; max(X, [], 1) + span], 1, []));

    % play the animation
    shown = 0;
    playback(h, (t(end) - t(1))/opts.Rate, @(c) frame(c));

    % move the bodies to the step at wall-clock time c (if it changed)
    function frame(c)
        k = find(t <= t(1) + opts.Rate*c, 1, 'last');
        if k == shown, return, end
        shown = k;
        [V, M] = bodyGeometry(s, x, k, opts.Scale);
        setVertices(h, V, M);
        title(sprintf('%s  t = %.3f s', opts.Title, t(k)));
    end

end
