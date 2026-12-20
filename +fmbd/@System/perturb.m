function x = perturb(s, x, dq)
%PERTURB Move a state along a tangent direction dq.
    build(s);
    [q, nu, u] = stateAt(s, x);
    x = state(s, retract(s, q, dq), nu, u);
end
