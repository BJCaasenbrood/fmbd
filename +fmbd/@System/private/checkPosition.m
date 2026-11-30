function checkPosition(free, value, name, id)
% Check a joint Position: one value per free coordinate, and rotations as a
% rotation vector of at most pi rad (beyond that the initial configuration
% cannot reach it; a common cause is an angle in degrees).
    nFree = nnz(free);
    assert(isempty(value) || numel(value) == nFree, id, ...
        '%s: %d value(s) expected.', name, nFree);
    if isempty(value), return, end
    rotation = value(find(free) > 3);
    assert(norm(rotation) <= pi + 1e-12, id, ['%s: the rotation %s is larger than pi rad. ' ...
        'Rotations are in radians, as a rotation vector of at most pi (use deg2rad for ' ...
        'degrees; an angle beyond pi is the same pose as that angle minus 2 pi).'], ...
        name, mat2str(rotation(:)', 4));
end
