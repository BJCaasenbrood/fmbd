function M = massMatrix(s, q)
% Mass matrix M(q), Eqs. (2.2) and (4.1).
    if ~isempty(s.kernel) % C++ kernel (same results)
        M = fmbdKernel('mass', s.kernel, q);
        return
    end
    M = zeros(s.nv);
    for i = 1:numel(s.units)
        B = s.units(i);
        c = B.cols;
        if B.elastic
            M(c, c) = elasticTerms(B, q.R(:,:,i), q.e(B.ecols));
        elseif ~B.frozen
            M(c(1:3), c(1:3)) = B.m*eye(3); % M is zero elsewhere: no blkdiag
            M(c(4:6), c(4:6)) = B.J;
        end
    end
end
