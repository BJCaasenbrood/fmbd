function q = updateTurns(s, q)
% Store the twist angles of q (joints and reference points) as the branch
% references for the next configuration, so the twist stays continuous over
% any number of turns (see rotationCoords). Call after each accepted step.
    if ~isempty(s.kernel) % C++ kernel (same results)
        [q.psiJ, q.psiR] = fmbdKernel('turns', s.kernel, q);
        return
    end
    qOld = q;
    for j = 1:numel(s.jointFrames)
        c = jointKin(s, j, qOld);
        q.psiJ(j) = c(6);
    end
    for k = 1:numel(s.refFrames)
        v = coord(s, 'ref', k, qOld);
        q.psiR(:,k) = v(4:6);
    end
    % the stored joint kinematics stay valid: the new references select the
    % same branch
    if ~isempty(s.kinCache) && isequal(s.kinCache.q, qOld)
        s.kinCache.q = q;
    end
end
