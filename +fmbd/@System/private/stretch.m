function [delta, Jd] = stretch(s, T, q)
% Transmission stretch delta = sum c_i s_i and its Jacobian, Section 5.3.
% T is an entry of s.transData, or its index (then the C++ kernel is used
% when it is set).
    if isnumeric(T)
        if ~isempty(s.kernel), [delta, Jd] = fmbdKernel('stretch', s.kernel, q, T); return, end
        T = s.transData(T);
    end
    delta = 0;
    Jd = zeros(1, s.nv);
    for i = 1:numel(T.terms)
        term = T.terms(i);
        [v, Jv] = coord(s, term.kind, term.idx, q);
        delta = delta + T.coef(i)*v(term.dir);
        Jd = Jd + T.coef(i)*Jv(term.dir, :);
    end
end
