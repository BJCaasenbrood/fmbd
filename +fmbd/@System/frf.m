function H = frf(s, x, f, opts)
%FRF Frequency response functions of the linear model.
%   H = s.frf(x, f) linearises about x (as statespace) and returns the
%   responses at the frequencies f (Hz): H(i,j,k) is output i over input j
%   at f(k), complex, in the units of the signals (e.g. rad/(N m)).
%   Without an output argument, s.frf(...) plots the magnitudes.
%   Options:
%     Inputs, Outputs   the signals to keep, by name (default: all)
%     Modes, Damping    as statespace (default: all modes, no added damping)
%     Input             inputs at the operating point (default: x.u)
%   Example: motor 1 torque to its encoder and to its link angle
%     s.frf(x0, logspace(-1, 3, 1000), Inputs = "tau1", Outputs = ["enc1", "th1"]);
    arguments
        s
        x struct = struct([])
        f double = logspace(-1, 3, 500)
        opts.Inputs string = string.empty
        opts.Outputs string = string.empty
        opts.Modes (1,1) double {mustBePositive} = inf
        opts.Damping double = 0
        opts.Input double = []
    end
    sys = s.statespace(x, Modes = opts.Modes, Damping = opts.Damping, Input = opts.Input);
    iIn = pick(opts.Inputs, sys.InputName, 'input');
    iOut = pick(opts.Outputs, sys.OutputName, 'output');
    B = sys.B(:, iIn);  C = sys.C(iOut, :);  D = sys.D(iOut, iIn);

    % diagonalise A once: H(w) = C V diag(1/(jw - lambda)) V^-1 B + D, so
    % each frequency costs only a scaling; a defective A uses direct solves
    [V, lambda] = eig(sys.A, 'vector');
    direct = rcond(V) < 1e-10;
    if ~direct, CV = C*V;  WB = V\B; end
    nf = numel(f);
    H = zeros(numel(iOut), numel(iIn), nf);
    for k = 1:nf
        jw = 2i*pi*f(k);
        if direct
            H(:,:,k) = C*((jw*eye(size(sys.A)) - sys.A)\B) + D;
        else
            H(:,:,k) = CV*(WB./(jw - lambda)) + D;
        end
    end

    if nargout == 0
        plotFrf(H, f, sys.InputName(iIn), sys.OutputName(iOut));
        clear H
    end
end

function idx = pick(names, list, kind)
% Indices of the signals called names (all when empty).
    if isempty(names), idx = 1:numel(list); return, end
    [found, idx] = ismember(names, string(list));
    assert(all(found), 'fmbd:frf', 'Unknown %s(s): %s. The %ss are %s.', kind, ...
           strjoin(names(~found), ', '), kind, strjoin(list, ', '));
end

function plotFrf(H, f, inNames, outNames)
% Magnitude and phase, one column per input.
    nIn = numel(inNames);
    for j = 1:nIn
        h = squeeze(H(:,j,:)).';  % frequencies down, outputs across
        if isvector(h), h = h(:); end
        subplot(2, nIn, j);
        loglog(f, abs(h), 'LineWidth', 1.2);  grid on
        title(sprintf('from %s', inNames{j}), 'Interpreter', 'none');
        if j == 1, ylabel('magnitude'); end
        legend(outNames, 'Interpreter', 'none', 'Location', 'best');
        subplot(2, nIn, nIn + j);
        semilogx(f, unwrap(angle(h))*180/pi, 'LineWidth', 1.2);  grid on
        xlabel('frequency (Hz)');
        if j == 1, ylabel('phase (deg)'); end
    end
end
