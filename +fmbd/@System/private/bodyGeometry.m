function [V, M] = bodyGeometry(s, x, k, scale)
% Geometry of each body at step k, for animations. A rigid body moves as a
% whole: M{i} is its 4x4 frame [R r; 0 1] and V{i} its nodes in that frame
% (fixed, so only M changes per frame). An elastic body deforms: M{i} = []
% and V{i} are its node positions in the world (deformation times scale).
    nb = numel(s.Bodies);
    V = cell(1, nb);
    M = cell(1, nb);
    for i = 1:nb
        u = s.bodyUnit(i);
        B = s.units(u);
        if B.elastic
            V{i} = vertices(s, i, x, k, scale);
        else
            rows = s.bodyOffset(i) + (1:s.Bodies{i}.nNode);
            V{i} = B.Xl(rows, :);
            if isempty(rows), V{i} = s.bodyCenter(:,i)'; end % point mass: its centre
            R = x.R(:,:,u,k);
            if all(isfinite(R), 'all') % (NaN: a diverged simulation, skipped by setVertices)
                [U, ~, W] = svd(R); % exactly orthonormal: no round-off shear
                R = U*W';
            end
            M{i} = [R, x.r(:,u,k); 0 0 0 1];
        end
    end
end
