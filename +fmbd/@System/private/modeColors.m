function [C, largest] = modeColors(s, x, a, v, V0)
% Node colours of a mode shape: the displacement of each node from V0 (the
% node positions at x) at the peak a*v of the mode; point masses grey.
% largest is the largest displacement, for the colour limits.
    nb = numel(s.Bodies);
    xm = s.perturb(x, a*v);
    C = cell(1, nb);
    largest = eps;
    for i = 1:nb
        if isempty(s.Bodies{i}.F)
            C{i} = [0.5 0.5 0.5];
        else
            C{i} = vecnorm(vertices(s, i, xm, 1, 1) - V0{i}, 2, 2);
            largest = max([largest; C{i}]);
        end
    end
end
