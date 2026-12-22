%% Tutorial 9 - Control: holding torques, FRFs, feedback and Simulink
% A two-link arm in a vertical plane, driven by motors on the base through
% elastic belts, as many robot arms are. We find the motor torques that
% hold it against gravity, look at its frequency responses, simulate a PD
% move with feedforward, and drive the model step by step as Simulink
% does. The bodies are point masses, so no meshing (and no Gmsh) is needed.
%
% Run it section by section (Ctrl+Enter), or render it with
% |publish('tut09_control')|.

addpath(fileparts(fileparts(mfilename('fullpath')))); % toolbox root

%% 1. The arm: links, base motors and belts
% Both links turn about the world y axis. Each motor sits on the base and
% drives the absolute angle of its link through a belt: a spring and damper
% on motor angle - link angle (transmission on the motor joint coordinate
% and on the link's rotation about world y, direction 5 of its reference
% point). The encoders measure the motor angles, the link angles are behind
% the belts.
g = 9.81;
m = [2 1];  L1 = 0.4;  c = [0.2 0.15];   % link masses (kg), upper length, centres (m)
Jm = 5e-3;  kBelt = 2e3;  cBelt = 0.5;   % rotor inertia, belt stiffness and damping

s = fmbd.System(Gravity = [0 0 -g]);
s.add(fmbd.Body.pointMass(m(1), [c(1) 0 0], 1e-3*eye(3), Name = 'upper'));
s.add(fmbd.Body.pointMass(m(2), [L1 + c(2) 0 0], 1e-3*eye(3), Name = 'lower'));
s.joint('ground', 'upper', 'revolute', Point = [0 0 0],  Axis = [0 1 0], Name = 'shoulder');
s.joint('upper',  'lower', 'revolute', Point = [L1 0 0], Axis = [0 1 0], Name = 'elbow');
links = {'upper', 'lower'};
for k = 1:2
    s.add(fmbd.Body.pointMass(0.1, [0 0 0], Jm*eye(3), Name = sprintf('rotor%d', k)));
    s.joint('ground', sprintf('rotor%d', k), 'revolute', Point = [0 0 0], Axis = [0 1 0], ...
            Name = sprintf('motor%d', k));
    s.transmission({sprintf('motor%d', k), links{k}}, [1 -1], Dirs = {1, 5}, ...
                   Stiffness = kBelt, Damping = cBelt);
    s.input(sprintf('tau%d', k), sprintf('motor%d', k));          % motor torque (N m)
    s.output(sprintf('enc%d', k), sprintf('motor%d', k));         % encoder (rad)
    s.output(sprintf('th%d', k), links{k}, [], 5);                % link angle (rad)
end
for k = 1:2, s.output(sprintf('w%d', k), sprintf('motor%d', k), Type = 'velocity'); end

%% 2. Holding torques: equilibrium with Hold
% Without torques, gravity pulls the arm down: there is no equilibrium at a
% raised pose. Hold = [joints] holds those joints where they are posed
% with the inputs, which become unknowns. x0.u are then the motor torques
% that hold the arm, and x0 is an exact equilibrium for linearize, modes,
% frf and simulate. One held joint per input; the held coordinate is the
% joint's last free one (here its rotation).
s.pose('shoulder', 0.6, 'elbow', -1.0);   % joint angles: link angles 0.6 and -0.4 rad
x0 = s.equilibrium(Hold = ["shoulder", "elbow"]);

% by hand: the torques balance gravity, u = dV/dth with V = g sum(m z)
th = [0.6; -0.4];
uHand = -g*[(m(1)*c(1) + m(2)*L1)*cos(th(1)); m(2)*c(2)*cos(th(2))];
fprintf('holding torques: fmbd %s, by hand %s N m\n', mat2str(x0.u', 4), mat2str(uHand', 4));

%% 3. Frequency responses
% frf linearises about x0 and gives the responses at the frequencies f, by
% signal name. Motor 1's torque to its encoder (collocated) shows the belt
% resonance as an antiresonance followed by a resonance; to the link angle
% behind the belt the response falls off after the resonance.
f = logspace(0, 3, 800);
figure('Color', 'w');
s.frf(x0, f, Inputs = "tau1", Outputs = ["enc1", "th1"]);

H = s.frf(x0, f, Inputs = "tau1", Outputs = "enc1"); % the numbers: outputs x inputs x f
% The modes at x0: two from gravity (with the torques held constant, gravity
% acts as a spring; negative = unstable), and the two belt modes
fm = s.modes(x0);
fprintf('modes at x0: %s Hz; |enc1/tau1| at 10 Hz: %.2g rad/(N m)\n', ...
        mat2str(fm', 3), interp1(f, abs(squeeze(H)), 10));

%% 4. A PD move with feedforward
% A smooth move of both links (a quintic in time), PD on the encoders plus
% the holding torques as feedforward. simulate calls Input once per step.
% Its gains on the outputs (here the PD) are found by probing it at the
% start and act inside the implicit step, like a spring and damper: they
% don't limit the step size. The rest of the controller (feedforward,
% filters, saturation, friction compensation) stays explicit, so any
% controller works.
q0 = th;  qf = th + [-0.5; 0.6];  T = 0.6;
ref = @(t) q0 + (qf - q0)*min(max(t/T, 0), 1)^3*(10 - 15*min(max(t/T, 0), 1) + 6*min(max(t/T, 0), 1)^2);
kp = 400;  kd = 20;                                   % PD gains (N m/rad, N m s/rad)
ctrl = @(t, y) kp*(ref(t) - [y.enc1; y.enc2]) - kd*[y.w1; y.w2] + x0.u;

[t, y, x] = s.simulate([0 1], Step = 2e-3, Initial = x0, Input = ctrl);
figure('Color', 'w');
plot(t, [y.th1 y.th2], t, cell2mat(arrayfun(ref, t', 'UniformOutput', false))', '--', 'LineWidth', 1.3);
grid on;  xlabel('t (s)');  ylabel('link angle (rad)');  legend('th1', 'th2', 'ref1', 'ref2');

% The same with all feedback one step late (Feedback = "off"), as a sampled
% controller: the derivative gain on the light rotor needs a step below
% about 2 Jm/kd = 5e-4 s, so at 2e-3 s the loop goes unstable.
lastwarn('');  w = warning('off', 'fmbd:simulate');
[~, yOff] = s.simulate([0 0.2], Step = 2e-3, Initial = x0, Input = ctrl, Feedback = "off");
warning(w);
fprintf('max |enc1 - start|: implicit feedback %.2f rad, one step late %.2g rad\n', ...
        max(abs(y.enc1 - q0(1))), max(abs(yOff.enc1 - q0(1))));
figure('Color', 'w');
s.animate(t, x, Title = 'PD move');

%% 5. Step by step, and in Simulink
% s.simulation gives the same integration one step at a time, for a
% controller outside simulate, e.g. a loop of your own. Each step: read the
% outputs, compute the inputs, update. Here the controller acts one step
% late, as a sampled controller, so the step must be small for this PD.
sm = s.simulation(Initial = x0, Step = 2e-4);
for k = 1:1000
    [yk, ~] = sm.outputs();
    sm.update(ctrl(sm.time(), yk));
end
fprintf('step by step: link angles at t = %.1f s: %s rad\n', sm.time(), ...
        mat2str([yk.th1 yk.th2], 3));

% In Simulink the model is a block: a MATLAB System block with System object
% fmbd.Plant (Simulate using: Interpreted execution) and parameters
% Model = s, Initial = x0, Step. Its input is the vector of inputs (order of
% s.InputName), its output the outputs (order of s.OutputName). Build the
% controller around it in Simulink.
disp(s.InputName);  disp(s.OutputName);

%% 6. Speed: the C++ kernel
% With the kernel (fmbd.buildKernel: compiled, or downloaded without a
% compiler), the steps, equilibrium and linearisation run in C++ with the
% same results. Systems use it automatically; Engine = "matlab" or "cpp"
% chooses.
for engine = ["matlab", "cpp"]
    s.Engine = engine;
    try
        tic;  s.simulate([0 1], Step = 2e-3, Initial = x0, Input = ctrl);
        fprintf('%-6s: %.2f s\n', engine, toc);
    catch err
        fprintf('%-6s: %s\n', engine, err.message); % no kernel: run fmbd.buildKernel
    end
end
s.Engine = "auto";
