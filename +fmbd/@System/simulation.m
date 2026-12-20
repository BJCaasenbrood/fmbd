function sm = simulation(s, opts)
%SIMULATION A simulation advanced one time step at a time.
%   sm = s.simulation() prepares a time integration that is advanced from
%   outside, e.g. by a controller in Simulink (see fmbd.Plant). As in
%   Simulink, each step has an output and an update phase. sm has the
%   functions:
%     [y, yv] = sm.outputs()   the outputs now, as a struct and as a vector
%                              (in the order of s.OutputName)
%     sm.update(u)             hold the inputs u (order of s.InputName)
%                              during one time step and advance
%     x = sm.state()           the state now, as one step of simulate's x
%     t = sm.time()            the time now
%   Example, a controller loop:
%     sm = s.simulation(Initial = x0, Step = 2e-4);
%     for k = 1:1000
%         [~, y] = sm.outputs();
%         sm.update(myController(sm.time(), y));
%     end
%   Options: Step (default 1e-3), Initial (start state, e.g. from
%   equilibrium), Input (the inputs at the start, default 0: they set the
%   start accelerations, so only acceleration outputs at the start depend
%   on them), Rho (numerical damping, default 0.8), Tol (Newton
%   tolerance, default 1e-8), Time (start time, default 0).
    arguments
        s
        opts.Step (1,1) double {mustBePositive} = 1e-3
        opts.Rho (1,1) double {mustBeInRange(opts.Rho, 0, 1)} = 0.8
        opts.Tol (1,1) double {mustBePositive} = 1e-8
        opts.Initial struct = struct([])
        opts.Input double = []
        opts.Time (1,1) double = 0
    end
    build(s);
    nIn = numel(s.inSignals);
    h = opts.Step;
    maxIter = 30;

    % generalised-alpha parameters, Eq. (7.1)
    rho = opts.Rho;
    alphaM = (2*rho - 1)/(rho + 1);
    alphaF = rho/(rho + 1);
    gam = 0.5 + alphaF - alphaM;
    bet = 0.25*(gam + 0.5)^2;
    ca = (1 - alphaF)/(1 - alphaM);
    P = struct('h', h, 'alphaM', alphaM, 'alphaF', alphaF, 'gam', gam, 'bet', bet, ...
               'ca', ca, 'tol', opts.Tol, 'maxIter', maxIter);
    kernelParams = [h, alphaM, alphaF, gam, bet, ca, opts.Tol, maxIter];

    % outputs: struct field names, and per signal the first signal on the
    % same joint, point or node set (its coordinates are computed once)
    outNames = matlab.lang.makeValidName(s.OutputName(:));
    keys = arrayfun(@(g) sprintf('%s %d', g.kind, g.idx), s.outSignals, 'UniformOutput', false);
    [~, first, group] = unique(keys, 'stable');
    outFirst = first(group);
    nOut = numel(outNames);
    yTemplate = cell2struct(num2cell(zeros(nOut, 1)), outNames, 1);
    if nOut == 0, yTemplate = struct(); end
    yNow = []; % the outputs of the current state, once known

    % start: accelerations and multipliers that satisfy Eq. (4.6)
    [q, nu] = stateAt(s, opts.Initial);
    u = zeros(nIn, 1);
    if ~isempty(opts.Input)
        assert(numel(opts.Input) == nIn, 'fmbd:simulation', '%d input value(s) expected (%s).', ...
               nIn, strjoin(s.InputName, ', '));
        u = opts.Input(:);
    end
    [nuDot, lambda] = accelerations(s, q, nu, u);
    a = nuDot; % auxiliary accelerations, Eq. (7.2)
    t = opts.Time;
    started = false;

    sm = struct('outputs', @outputsNow, 'update', @update, 'state', @stateNow, ...
                'time', @timeNow);

    function [y, yv] = outputsNow()
        if isempty(yNow) % not yet known for this state (the kernel's step returns them)
            [~, yNow] = outputs(s, q, nu, nuDot, outNames, outFirst);
        end
        yv = yNow;
        y = yTemplate; % fields set one by one: cheaper than cell2struct each step
        for i = 1:nOut, y.(outNames{i}) = yv(i); end
    end

    function update(uNew)
        if numel(uNew) ~= nIn % (not assert: its message would be built every step)
            error('fmbd:simulation', '%d input value(s) expected (%s).', nIn, strjoin(s.InputName, ', '));
        end
        u = double(uNew(:));
        if ~started % the first input sets the start accelerations
            [nuDot, lambda] = accelerations(s, q, nu, u);
            a = nuDot;
        end
        if ~isempty(s.kernel) % the whole step in the C++ kernel (same results)
            [q, nu, nuDot, a, lambda, info, yNow] = fmbdKernel('step', s.kernel, q, nu, nuDot, a, ...
                                                               lambda, u, kernelParams);
            if info(1) == P.maxIter && info(2) > 1e3*P.tol
                warning('fmbd:simulate', 'Newton did not converge at t = %g s; try a smaller Step.', t + h);
            end
        else
            % the step itself is a local function: shared (nested) variables
            % are slow to access in MATLAB's inner loops
            [q, nu, nuDot, a, lambda] = integrate(s, q, nu, nuDot, a, lambda, u, t, P);
            yNow = []; % the outputs of the new state, computed when asked
        end
        t = t + h;
        started = true;
    end

    function x = stateNow()
        x = state(s, q, nu, u);
    end

    function tNow = timeNow()
        tNow = t;
    end
end

function [q, nu, nuDot, a, lambda] = integrate(s, q, nu, nuDot, a, lambda, u, t, P)
% One generalised-alpha step from t to t + h: Newton iterations on the new
% accelerations and multipliers, Eqs. (4.6) and (7.4), then the velocities
% projected onto the constraints, Eq. (7.5).
    n = numel(nu);
    nc = numel(lambda);
    h = P.h;
    nuDotNew = nuDot;
    previous = inf;
    for it = 1:P.maxIter
        [qNew, nuNew] = predict(s, q, nu, nuDot, a, nuDotNew, P);
        if it == 1 % tangents once per step (modified Newton)
            [F, Kt, Ct, M] = forces(s, qNew, nuNew, u);
        else
            [F, ~, ~, M] = forces(s, qNew, nuNew, u, false);
        end
        [g, G] = constraints(s, qNew);

        residual = [M*nuDotNew - F + G'*lambda; g/(h^2*P.bet*P.ca)]; % Eq. (4.6)
        S = [M + h*P.gam*P.ca*Ct + h^2*P.bet*P.ca*Kt, G'; G, zeros(nc)]; % Eq. (7.4)
        dx = -S\residual;
        nuDotNew = nuDotNew + dx(1:n);
        lambda = lambda + dx(n+1:end);

        change = norm(dx(1:n))/(1 + norm(nuDotNew));
        converged = change <= P.tol;
        atRoundOff = change >= previous && change < 1e3*P.tol;
        if converged || atRoundOff, break, end
        previous = change;
    end
    if it == P.maxIter && change > 1e3*P.tol
        warning('fmbd:simulate', 'Newton did not converge at t = %g s; try a smaller Step.', t + h);
    end

    % accept the step, and keep the twist angles continuous
    [q, nu, a] = predict(s, q, nu, nuDot, a, nuDotNew, P);
    nuDot = nuDotNew;
    q = updateTurns(s, q);

    % project the velocities onto the constraints, Eq. (7.5)
    if nc > 0
        [~, G] = constraints(s, q);
        M = massMatrix(s, q);
        sol = [M, G'; G, zeros(nc)]\[zeros(n, 1); -G*nu];
        nu = nu + sol(1:n);
    end
end

function [qNew, nuNew, aNew] = predict(s, q, nu, nuDot, a, nuDotNew, P)
% Configuration and velocities after the step for the accelerations
% nuDotNew, Eqs. (7.2) and (7.3).
    h = P.h;
    aNew = ((1 - P.alphaF)*nuDotNew + P.alphaF*nuDot - P.alphaM*a)/(1 - P.alphaM);
    qNew = retract(s, q, h*(nu + h*(0.5 - P.bet)*a + h*P.bet*aNew));
    nuNew = nu + h*(1 - P.gam)*a + h*P.gam*aNew;
end

function [y, values] = outputs(s, q, nu, nuDot, names, first)
% Output signals as a struct with the fields names, and as a vector.
% Signal i reuses the coordinates of signal first(i) (same joint, point or
% node set). nuDot is needed for acceleration outputs.
    nOut = numel(s.outSignals);
    if ~isempty(s.kernel) % C++ kernel (same results)
        values = fmbdKernel('outputs', s.kernel, q, nu, nuDot);
        y = cell2struct(num2cell(values), names, 1);
        if nOut == 0, y = struct(); end
        return
    end
    values = zeros(nOut, 1);
    coords = cell(nOut, 1);
    Jcs = cell(nOut, 1);
    for i = 1:nOut
        sig = s.outSignals(i);
        if first(i) == i
            [coords{i}, Jcs{i}] = coord(s, sig.kind, sig.idx, q);
        end
        J = Jcs{first(i)}(sig.dir, :);
        switch sig.type
            case 'displacement'
                values(i) = coords{first(i)}(sig.dir);
            case 'velocity'
                values(i) = J*nu;
            otherwise % acceleration: J*nuDot + dJ/dt*nu
                values(i) = J*nuDot;
                if any(nu) % dJ/dt by central differences along nu
                    e = 1e-6/norm(nu);
                    [~, Jp] = coord(s, sig.kind, sig.idx, retract(s, q, e*nu));
                    [~, Jm] = coord(s, sig.kind, sig.idx, retract(s, q, -e*nu));
                    values(i) = values(i) + (Jp(sig.dir, :) - Jm(sig.dir, :))*nu/(2*e);
                end
        end
    end
    y = cell2struct(num2cell(values), names, 1);
    if nOut == 0, y = struct(); end
end
