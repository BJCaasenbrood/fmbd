function [t, y, x] = simulate(s, tspan, opts)
%SIMULATE Simulate the system in time.
%   [t, y, x] = s.simulate([t0 t1]) starts in the initial configuration and
%   returns the time t, the outputs y (struct) and the states x, with
%   fields r, R (frame positions and rotations per unit), e (modal
%   coordinates), nu (velocities) and u (inputs).
%   Options:
%     Step     time step (default 1e-3)
%     Input    controller u = f(t, y), using the outputs of the previous step
%     Initial  start state, e.g. from equilibrium
%     Rho      numerical damping, 0..1 (default 0.8; 1 = none)
%     Tol      Newton tolerance (default 1e-8)
%   For a controller outside MATLAB's loop (e.g. Simulink), see simulation.
    arguments
        s
        tspan (1,2) double
        opts.Step (1,1) double {mustBePositive} = 1e-3
        opts.Input = []
        opts.Rho (1,1) double {mustBeInRange(opts.Rho, 0, 1)} = 0.8
        opts.Tol (1,1) double {mustBePositive} = 1e-8
        opts.Initial struct = struct([])
    end
    build(s);

    % time grid
    nSteps = max(1, round(diff(tspan)/opts.Step));
    h = diff(tspan)/nSteps;
    t = tspan(1) + h*(0:nSteps)';

    start = @(u0) s.simulation(Step = h, Initial = opts.Initial, Input = u0, Rho = opts.Rho, ...
                               Tol = opts.Tol, Time = tspan(1));
    sm = start([]);
    [yk, yv] = sm.outputs();
    if ~isempty(opts.Input) % the first input sets the start accelerations
        sm = start(opts.Input(t(1), yk));
        [yk, yv] = sm.outputs();
    end

    % storage: one state per step, joined at the end
    xs = repmat(sm.state(), nSteps + 1, 1);
    nIn = numel(xs(1).u);
    Y = zeros(numel(yv), nSteps+1);
    Y(:,1) = yv;

    for k = 1:nSteps
        u = zeros(nIn, 1);
        if ~isempty(opts.Input), u = opts.Input(t(k), yk); end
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
