function [c, Jinv] = rotationCoords(R, psiRef)
% Rotation coordinates c = [sx; sy; psi] of a rotation R = S*Rz(psi): psi is
% the twist about axis 3, continuous over any number of turns (the branch
% nearest psiRef, see axisTwist), and [sx; sy; 0] the rotation vector of
% the tilt S about an axis in the 1-2 plane (below pi). For a turn about
% axis 3 alone, or small angles, c equals the rotation vector log(R). Jinv
% maps the angular velocity w (body frame, dR/dt = R*hat(w)) to the rates:
% dc/dt = Jinv*w. Section 5.2.
    psi = axisTwist(R, 3, psiRef);
    Tz = [cos(psi) -sin(psi) 0; sin(psi) cos(psi) 0; 0 0 1];
    sv = logso3(R*Tz');
    sv(3) = 0; % round-off: the tilt axis lies in the 1-2 plane
    c = [sv(1); sv(2); psi];

    % w = Tz'*dexp(sv)*[sx'; sy'; 0] + [0; 0; psi']
    Ts = dexp(sv);
    Jinv = inv([Tz'*Ts(:, 1:2), [0; 0; 1]]);
end
