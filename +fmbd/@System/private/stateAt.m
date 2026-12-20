function [q, nu, u] = stateAt(s, x, k)
% Configuration q, velocities nu and inputs u at step k (default: the last)
% of a state struct x as made by state and stateSteps; the initial
% configuration at rest when x is empty. The layout of x is known only
% here, in state and in stateSteps.
    if isempty(x)
        q = s.q0;
        nu = s.nu0;
        u = zeros(numel(s.inSignals), 1);
        return
    end
    if nargin < 3, k = size(x.nu, 2); end
    q = struct('r', x.r(:,:,k), 'R', x.R(:,:,:,k), 'e', x.e(:,k), ...
               'psiJ', zeros(1, numel(s.jointFrames)), 'psiR', zeros(3, numel(s.refFrames)));
    if isfield(x, 'psiJ'), q.psiJ = x.psiJ(:,k)'; end % twist references (older states: 0)
    if isfield(x, 'psiR'), q.psiR = reshape(x.psiR(:,k), 3, []); end
    nu = x.nu(:,k);
    u = zeros(numel(s.inSignals), 1);
    if isfield(x, 'u') && ~isempty(x.u), u = x.u(:,k); end
end
