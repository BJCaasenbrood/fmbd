function x = stateSteps(xs)
% Join one-step states xs (struct array, see state) into one state struct
% along time, the last dimension of each field: r (3 x units x steps),
% R (3 x 3 x units x steps), the others (n x steps).
    x = struct();
    for f = fieldnames(xs)'
        switch f{1}
            case 'r', x.r = cat(3, xs.r);
            case 'R', x.R = cat(4, xs.R);
            otherwise, x.(f{1}) = [xs.(f{1})];
        end
    end
end
