function [nuDot, lambda] = accelerations(s, q, nu, u)
% Accelerations and multipliers that satisfy the equations of motion with
% the constraints differentiated twice, Eq. (4.6):
%   [M G'; G 0] [nuDot; lambda] = [F; -dG/dt*nu]
% e.g. to start a simulation, or for the constraint forces of a linearisation.
    [F, ~, ~, M] = forces(s, q, nu, u, false);
    [~, G] = constraints(s, q);
    n = numel(nu);
    nc = size(G, 1);
    sol = lsqminnorm([M, G'; G, zeros(nc)], [F; -convective(s, q, nu)]);
    nuDot = sol(1:n);
    lambda = sol(n+1:end);
end
