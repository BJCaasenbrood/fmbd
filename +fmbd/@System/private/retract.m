function q = retract(s, q, dq)
% Increment q by dq: positions add (world), rotations update on the right
% (unit frame), modal coordinates add. Eq. (1.2).
    if ~isempty(s.kernel) % C++ kernel (same results)
        q = fmbdKernel('retract', s.kernel, q, dq);
        return
    end
    for i = 1:numel(s.units)
        c = s.units(i).cols;
        if isempty(c), continue, end % frozen
        q.r(:, i) = q.r(:, i) + dq(c(1:3));
        q.R(:,:,i) = q.R(:,:,i)*expso3(dq(c(4:6)));
        q.e(s.units(i).ecols) = q.e(s.units(i).ecols) + dq(c(7:end));
    end
end
