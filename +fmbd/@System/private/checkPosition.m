function checkPosition(free, value, name, id)
% Check a joint Position: one value per free coordinate. Rotations are the
% twist about the joint's axis 3 (any angle, also several turns) and the
% tilt about axes 1 and 2 (a rotation vector below pi), see rotationCoords.
% A twist beyond a full turn warns, as it is often an angle in degrees.
    nFree = nnz(free);
    assert(isempty(value) || numel(value) == nFree, id, ...
        '%s: %d value(s) expected.', name, nFree);
    if isempty(value), return, end
    dirs = find(free);
    tilt = value(dirs == 4 | dirs == 5);
    twist = value(dirs == 6);
    assert(norm(tilt) < pi, id, ['%s: the tilt %s about axes 1 and 2 must be below pi rad ' ...
           '(radians; use deg2rad for degrees).'], name, mat2str(tilt(:)', 4));
    if any(abs(twist) > 2*pi)
        warning(id, '%s: a twist of %.4g rad is more than a full turn; degrees intended? Use deg2rad.', ...
                name, twist(abs(twist) > 2*pi));
    end
end
