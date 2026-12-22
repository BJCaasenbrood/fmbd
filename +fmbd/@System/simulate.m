function [t, y, x] = simulate(s, tspan, opts)
%SIMULATE Simulate the system in time.
%   [t, y, x] = s.simulate([t0 t1]) starts in the initial configuration and
%   returns the time t, the outputs y (struct) and the states x, with
%   fields r, R (frame positions and rotations per unit), e (modal
%   coordinates), nu (velocities) and u (inputs).
%   Options:
%     Step     time step (default 1e-3)
%     Input    controller u = f(t, y), called once per step with the outputs
%              of the previous step (its gains act without delay: Feedback)
%     Initial  start state, e.g. from equilibrium
%     Rho      numerical damping, 0..1 (default 0.8; 1 = none)
%     Tol      Newton tolerance (default 1e-8)
%     Feedback "auto" (default): the gains of Input on the position and
%              velocity outputs (du/dy) are found by probing Input at the
%              start, and act without the one-step delay, as a spring and
%              damper; so a stiff controller does not limit Step. Input
%              itself is still called once per step, with the outputs of
%              the previous step, and any controller works: the rest of
%              it (feedforward, friction, filters, saturation) stays
%              explicit. Input then gets the time at the end of the step,
%              where the fed-back outputs are taken, so references stay
%              in phase. Probing calls Input a few times at the start
%              time; a controller that counts its calls instead of using
%              t would run ahead. "off": all feedback one step late, as
%              by a sampled controller (Input gets the start of the step).
%   For a controller outside MATLAB's loop (e.g. Simulink), see simulation.
    arguments
        s
        tspan (1,2) double
        opts.Step (1,1) double {mustBePositive} = 1e-3
        opts.Input = []
        opts.Rho (1,1) double {mustBeInRange(opts.Rho, 0, 1)} = 0.8
        opts.Tol (1,1) double {mustBePositive} = 1e-8
        opts.Initial struct = struct([])
        opts.Feedback (1,1) string {mustBeMember(opts.Feedback, ["auto", "off"])} = "auto"
    end
    build(s);

    % time grid
    nSteps = max(1, round(diff(tspan)/opts.Step));
    h = diff(tspan)/nSteps;
    t = tspan(1) + h*(0:nSteps)';

    start = @(u0, D) s.simulation(Step = h, Initial = opts.Initial, Input = u0, Rho = opts.Rho, ...
                                  Tol = opts.Tol, Time = tspan(1), Feedback = D);
    sm = start([], []);
    [yk, yv] = sm.outputs();
    implicit = false;
    if ~isempty(opts.Input) % the first input sets the start accelerations
        D = [];
        if opts.Feedback == "auto", D = feedbackGains(s, opts.Input, t(1), yk); end
        implicit = any(D, 'all');
        sm = start(opts.Input(t(1), yk), D);
        [yk, yv] = sm.outputs();
    end

    % storage: one state per step, joined at the end
    xs = repmat(sm.state(), nSteps + 1, 1);
    nIn = numel(xs(1).u);
    Y = zeros(numel(yv), nSteps+1);
    Y(:,1) = yv;

    for k = 1:nSteps
        u = zeros(nIn, 1);
        % with implicit feedback the inputs act at the end of the step, on the
        % outputs there: time-dependent references must be from then too
        if ~isempty(opts.Input), u = opts.Input(t(k + implicit), yk); end
        sm.update(u);
        [yk, yv] = sm.outputs();
        xs(k+1) = sm.state();
        Y(:,k+1) = yv;
    end
    x = stateSteps(xs);

    y = struct();
    for i = 1:numel(s.outSignals)
        y.(matlab.lang.makeValidName(s.Outputs(i).Name)) = Y(i,:)';
    end
end

function D = feedbackGains(s, f, t, y)
% du/dy of the controller f at (t, y), from central differences on each
% position and velocity output with three probe steps dy. Each difference
% is fitted as K + c/dy: K the gain, c a jump at y (a sign, as in friction
% compensation), so the gain survives the jump. An entry that does not fit
% (a smooth but strongly nonlinear term) is left out: it stays explicit.
    names = fieldnames(y);
    nIn = numel(s.inSignals);
    D = zeros(nIn, numel(names));
    for j = find(~strcmp({s.outSignals.type}, 'acceleration'))
        dy = [1e-4 1e-3 1e-2]*max(1, abs(y.(names{j})));
        d = zeros(nIn, 3);
        for k = 1:3
            yp = y;  yp.(names{j}) = y.(names{j}) + dy(k);
            ym = y;  ym.(names{j}) = y.(names{j}) - dy(k);
            d(:,k) = (reshape(f(t, yp), [], 1) - reshape(f(t, ym), [], 1))/(2*dy(k));
        end
        c = (d(:,1) - d(:,2))/(1/dy(1) - 1/dy(2));
        K = d(:,1) - c/dy(1);
        fits = abs(K + c/dy(3) - d(:,3)) <= 1e-3*(abs(K) + abs(d(:,3))) + 1e-9;
        D(fits, j) = K(fits);
    end
end
