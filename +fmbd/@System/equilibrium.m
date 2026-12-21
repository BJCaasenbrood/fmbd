function [x, info] = equilibrium(s, opts)
%EQUILIBRIUM Static equilibrium.
%   [x, info] = s.equilibrium() solves for the rest state under gravity,
%   springs and constant inputs. Free mechanisms keep their position. x
%   can be used for simulate, linearize, statespace and modes; info has
%   the fields converged, iterations, force and constraint.
%   Options: Input, Initial, Tol (default 1e-10), MaxIter (default 100),
%   Hold.
%   Hold = ["shoulder", "elbow"] holds those joints where they start (their
%   pose) with the inputs, which become unknowns: x.u are then the holding
%   inputs, e.g. the motor torques that keep an arm in place against
%   gravity. One joint per input; the held coordinate is the last free one
%   of each joint (the twist about its z axis for revolute and spherical
%   joints). The other coordinates (tilt, belts, modes) settle as usual.
    arguments
        s
        opts.Input double = []
        opts.Hold string = string.empty
        opts.Initial struct = struct([])
        opts.Tol (1,1) double {mustBePositive} = 1e-10
        opts.MaxIter (1,1) double = 100
    end
    build(s); % ensure that the system is built
    q = stateAt(s, opts.Initial);
    n = s.nv;
    nu = zeros(n, 1);
    u = inputVector(s, opts.Input);
    L = max([1; abs(q.r(:))]); % model size, for the constraint tolerance

    % held joint coordinates: [joint, coordinate, value at the start]
    hold = zeros(0, 3);
    for name = opts.Hold(:)'
        [kind, j] = lookup(s, char(name), true);
        assert(strcmp(kind, 'joint'), 'fmbd:equilibrium', 'Hold: %s is not a joint.', name);
        c = coord(s, 'joint', j, q);
        k = nnz(s.Joints(j).free);
        assert(k > 0, 'fmbd:equilibrium', 'Hold: joint %s has no free coordinate.', name);
        hold(end+1, :) = [j, k, c(k)]; %#ok<AGROW>
    end
    nIn = numel(u);
    assert(isempty(hold) || size(hold, 1) == nIn, 'fmbd:equilibrium', ...
           'Hold needs one joint per input: %d joint(s), %d input(s) (%s).', ...
           size(hold, 1), nIn, strjoin(s.InputName, ', '));

    [F, g, G] = balance(s, q, nu, u, hold);
    lambda = lsqminnorm(G(1:end-size(hold, 1), :)', F);
    r = [F - G(1:end-size(hold, 1), :)'*lambda; g]; % force balance, constraints
    err = @(r, F) [norm(r(1:n))/max(norm(F), 1), max(abs([r(n+1:end); 0]))/L];
    merit = @(e) e(1) + e(2);

    % solve for the equilibrium with a modified Newton method
    best = inf; stall = 0; conv = false;  Kt = []; age = 0;
    for it = 1:opts.MaxIter
        
        e = err(r, F); % compute the force and constraint residuals
        if all(e < opts.Tol), conv = true;  break, end % converged!
        m = max(e/opts.Tol); % progress measure

        if m < 0.5*best
            best = m;  
            stall = 0;
        elseif age > 1
            Kt = []; % slow with an old tangent: refresh it first
        else
            stall = stall + 1; % slow even with a fresh tangent
        end

        if stall >= 3 % plateau: round-off floor, or no equilibrium
            conv = all(e < 1e3*opts.Tol);
            break
        end

        % (re)-compute the tangent stiffness matrix if needed (improves convergence)
        if isempty(Kt) || age >= 10 % modified Newton: reuse the tangent
            Kt = frameStiffness(s, q, u, lambda);  age = 0;
        end

        % Newton step split by the constraints, Eq. (8.2): correct them, then
        % balance the forces in the directions they allow (null space of G)
        r1 = r(1:n);
        nc = numel(lambda);
        Gj = G(1:nc, :);  % the joint constraints; held coordinates below them
        dc = -lsqminnorm(Gj, g(1:nc));
        N  = null(Gj);  if isempty(Gj), N = eye(n); end
        Kr = N'*Kt*N;
        du = zeros(nIn, 1);
        if isempty(hold)
            z = lsqminnorm(Kr, N'*(r1 - Kt*dc)); % free mechanisms stay
        else
            % the inputs as unknowns: Kr*z - Br*du balances the forces and
            % H*dq = -h holds the coordinates. The hold rows are scaled to
            % the stiffness, or lsqminnorm drops them as round-off.
            B = inputMatrix(s, q);
            H = G(nc+1:end, :);
            sc = max(norm(Kr, 1), 1);
            sol = lsqminnorm([Kr, -sc*(N'*B); sc*(H*N), zeros(nIn)], ...
                             [N'*(r1 - Kt*dc); -sc*(g(nc+1:end) + H*dc)]);
            z = sol(1:end-nIn);
            du = sc*sol(end-nIn+1:end);
        end
        dq = dc + N*z;
        dLambda = lsqminnorm(Gj', r1 - Kt*dq);
        if ~isempty(hold), dLambda = lsqminnorm(Gj', r1 - Kt*dq + B*du); end
        a = 1;  m0 = merit(e);

        for ls = 1:6 % backtracking line search
            qNew = retract(s, q, a*dq);  lambdaNew = lambda + a*dLambda;  uNew = u + a*du;
            [FNew, gNew, GNew] = balance(s, qNew, nu, uNew, hold);
            rNew = [FNew - GNew(1:end-size(hold, 1), :)'*lambdaNew; gNew];
            if merit(err(rNew, FNew)) < m0 || ls == 6, break, end
            a = a/2;
        end

        [q, lambda, u, F, G, g, r] = deal(qNew, lambdaNew, uNew, FNew, GNew, gNew, rNew);
        q = updateTurns(s, q); % keep the twist angles continuous
        age = age + 1; % count iterations since the last tangent update
    end
    e = err(r, F); % compute the force and constraint residuals
    info = struct('converged', conv, 'iterations', it, 'force', e(1), 'constraint', e(2)*L);
    
    % no equilibrium found warning
    if ~conv
        warning('fmbd:equilibrium', ['No equilibrium found after %d iterations (force residual ' ...
            '%.1e, constraint residual %.1e); a free coordinate may carry a net force.'], ...
            it, e(1), e(2)*L);
    end

    % return the state at equilibrium
    x = state(s, q, nu, u);
end

function [F, g, G] = balance(s, q, nu, u, hold)
% Forces, and the constraints followed by the held coordinates (h = 0).
    F = forces(s, q, nu, u, false);
    [g, G] = constraints(s, q);
    for i = 1:size(hold, 1)
        [c, Jc] = coord(s, 'joint', hold(i,1), q);
        g = [g; c(hold(i,2)) - hold(i,3)]; %#ok<AGROW>
        G = [G; Jc(hold(i,2), :)]; %#ok<AGROW>
    end
end

function K = frameStiffness(s, q, u, lambda)
% Tangent stiffness for equilibrium: differences over the frame coordinates
% only, plus the modal stiffness Kc of the elastic units. Keep central
% differences: forward ones blur the exact zero stiffness of a free
% mechanism, which then moves instead of keeping its position.
    frames = arrayfun(@(B) B.cols(1:min(6, end)), s.units, 'UniformOutput', false); % none if frozen
    K = stiffness(s, q, u, lambda, [], [frames{:}]);
    for B = s.units(logical([s.units.elastic]))
        modal = B.cols(7:end);
        K(modal, modal) = K(modal, modal) + B.Kc;
    end
end
