function [psi, row] = axisTwist(R, k, psiRef)
% Twist angle of the rotation R about axis k (1, 2 or 3): the angle of the
% turn about k in R = S*R_k(psi), with S a tilt about an axis normal to k.
% Continuous over any number of turns (the branch nearest psiRef) and
% exactly the angle for a turn about k alone. row maps the angular velocity
% w (body frame, dR/dt = R*hat(w)) to the rate: dpsi/dt = row*w.
% psi = atan2(N, D), N = R(j,i) - R(i,j), D = R(i,i) + R(j,j), with (i, j, k) cyclic.
    i = mod(k, 3) + 1;
    j = mod(k + 1, 3) + 1;
    N = R(j,i) - R(i,j);
    D = R(i,i) + R(j,j);
    psi = atan2(N, D);
    psi = psi + 2*pi*round((psiRef - psi)/(2*pi));
    if nargout < 2, return, end

    % rates: dR/dt = R*hat(w), so for w = e_m the change of R is R*hat(e_m)
    row = zeros(1, 3);
    n2 = N^2 + D^2;
    if n2 < 1e-24, return, end % tilt of pi: the twist is undefined
    E = {[0 0 0; 0 0 -1; 0 1 0], [0 0 1; 0 0 0; -1 0 0], [0 -1 0; 1 0 0; 0 0 0]};
    for m = 1:3
        dR = R*E{m};
        row(m) = (D*(dR(j,i) - dR(i,j)) - N*(dR(i,i) + dR(j,j)))/n2;
    end
end
