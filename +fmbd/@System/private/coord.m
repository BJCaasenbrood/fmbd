function [v, Jv] = coord(s, kind, idx, q)
% Coordinates and Jacobian of a joint, reference point or node set.
    if ~isempty(s.kernel) % C++ kernel (same results)
        code = 1*strcmp(kind, 'joint') + 2*strcmp(kind, 'ref');
        if code == 0, code = 3; end % node set
        [v, Jv] = fmbdKernel('coord', s.kernel, q, code, idx);
        return
    end
    switch kind
        case 'joint' % the free joint coordinates
            [coords, Jc] = jointKin(s, idx, q);
            free = s.jointFrames(idx).free;
            v = coords(free);
            Jv = Jc(free, :);

        case 'ref' % displacement, and per world axis the twist about it (continuous over turns)
            ref = s.refFrames(idx);
            [ra, Ra, Ja, Jw] = anchorKin(s, ref.anchor, q);
            psiRef = zeros(3, 1);
            if isfield(q, 'psiR'), psiRef = q.psiR(:, idx); end
            phi = zeros(3, 1);
            Jphi = zeros(3, 3);
            for k = 1:3
                [phi(k), Jphi(k,:)] = axisTwist(Ra, k, psiRef(k));
            end
            v = [ra + Ra*ref.s - ref.x0; phi];
            Jv = [Ja - Ra*hat(ref.s)*Jw; Jphi*Jw];

        otherwise % node set: mean displacement of its nodes
            set = s.nodeSets(idx);
            B = s.units(set.body);
            c = B.cols;
            R = q.R(:,:,set.body);
            u = set.u0 + set.Phi*q.e(B.ecols);
            v = q.r(:, set.body) + R*u - set.x0;
            Jv = zeros(3, s.nv);
            Jv(:, c(1:3)) = eye(3);
            Jv(:, c(4:6)) = -R*hat(u);
            Jv(:, c(7:end)) = R*set.Phi;
    end
end
