function B = inputMatrix(s, q)
% Generalised force of each input per unit value: the inputs u add B*u to F.
    B = zeros(s.nv, numel(s.inSignals));
    for i = 1:numel(s.inSignals)
        sig = s.inSignals(i);
        if strcmp(sig.kind, 'ref') && sig.dir > 3 % moment in world axes on a reference point
            [~, Ra, ~, Jw] = anchorKin(s, s.refFrames(sig.idx).anchor, q);
            B(:,i) = Jw'*Ra(sig.dir - 3, :)'; % Jw'*(Ra'*e_dir)
        else % force or torque on a joint coordinate, point or node set
            [~, Ju] = coord(s, sig.kind, sig.idx, q);
            B(:,i) = Ju(sig.dir, :)';
        end
    end
end
