function x = state(s, q, nu, u)
% A one-step state struct as returned by simulate. psiJ and psiR are the
% twist angles of the joints (about their axis 3) and of the reference
% points (about world x, y, z, stacked), continuous over turns.
    if nargin < 4, u = zeros(numel(s.inSignals), 1); end
    x = struct('r', q.r, 'R', q.R, 'e', q.e, 'nu', nu, 'u', u, ...
               'psiJ', q.psiJ(:), 'psiR', q.psiR(:));
end
