function setVertices(h, V, M)
%SETVERTICES Move bodies drawn by drawBodies to the positions V{i}. With
% frames M, a body drawn in its own frame only gets its new matrix M{i}.
% A rotation matrix is a valid transform, but the graphics driver's check
% can still warn (DiceyTransformMatrix) on each frame: silence only that.
w = warning('off', 'MATLAB:hg:DiceyTransformMatrix');
restore = onCleanup(@() warning(w));
for i = 1:numel(h)
    if nargin > 2 && ~isempty(M{i})
        % a diverged simulation gives NaN, which hgtransform rejects
        if all(isfinite(M{i}), 'all'), set(h(i).Parent, 'Matrix', M{i}); end
    elseif isa(h(i), 'matlab.graphics.primitive.Patch')
        set(h(i), 'Vertices', V{i});
    else
        set(h(i), 'XData', V{i}(1), 'YData', V{i}(2), 'ZData', V{i}(3));
    end
end
end
