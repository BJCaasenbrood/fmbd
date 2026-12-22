# fmbd — Flexible Multi-Body Dynamics in MATLAB

[![CI](https://github.com/BJCaasenbrood/fmbd/actions/workflows/ci.yml/badge.svg)](https://github.com/BJCaasenbrood/fmbd/actions/workflows/ci.yml)
[![coverage](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/BJCaasenbrood/fmbd/badges/coverage.json)](https://github.com/BJCaasenbrood/fmbd/actions/workflows/ci.yml)
[![MATLAB](https://img.shields.io/badge/MATLAB-R2022a%2B-orange.svg)](https://www.mathworks.com/products/matlab.html)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=BJCaasenbrood/fmbd)

fmbd builds dynamic models of mechanisms from STL parts. Rigid parts only need their surface or
their mass properties. Elastic parts are meshed with Gmsh and reduced to a few modes that move with
the part. The parts are connected with joints, couplings, ties, springs, dampers and
transmissions such as belts and gears.

A model can be simulated through large motions with a controller in the loop, solved for its
static equilibrium, and linearised about any pose to get modes and state-space models. The linear
models include the stiffness from gravity and preloads, so they change with the pose of the
mechanism, as they do for a real robot arm.

```matlab
addpath('path/to/PDEToolbox');
setenv('GMSH', '/path/to/gmsh'); % if gmsh is not on the PATH

alu  = fmbd.material(70e9, 0.33, 2700);
link = fmbd.Body.rigid('link.stl', 7850, Scale = 1e-3); % STL in mm
tool = fmbd.Body.elastic('tool.stl', alu, Size = 3, Scale = 1e-3, Modes = 10);

s = fmbd.System(Gravity = [0 0 -9.81]);
s.add(link);
s.add(tool);
s.joint('ground', 'link', 'revolute', Point = [0 0 0], Name = 'shoulder', Position = 0.3);
s.joint('link', s.couple('tool', @(X) X(:,1) < 0.201), 'fixed'); % bolt the tool's flange
s.input('tau', 'shoulder');
s.output('th', 'shoulder');
s.output('w', 'shoulder', Type = 'velocity');

% a PD-controlled move
[t, y, x] = s.simulate([0 1], Input = @(t, y) 80*(1 - y.th) - 8*y.w);
s.animate(t, x, Scale = 100); % deformation magnified

% linear analysis about the equilibrium
x0 = s.equilibrium();
[f, V] = s.modes(x0); % s.plotMode(x0, V(:,k)) shows mode k
sys = s.statespace(x0, Modes = 20, Format = "ss"); % needs the Control System Toolbox
s.frf(x0, logspace(0, 3, 500), Inputs = "tau", Outputs = "th"); % frequency response (plot)

% another pose: set joint positions (rad; twist about the joint axis: any angle), then solve again
s.pose('shoulder', 0.8);
x1 = s.equilibrium();
% an arm that gravity would move (e.g. free about its joint axes): hold the pose with the inputs
x2 = s.equilibrium(Hold = "shoulder");   % x2.u = the holding torque
```

## Controllers and Simulink
`simulate` calls `Input = @(t, y) ...` once per time step, with the outputs of the step before; the
controller's gains on the outputs act without delay (below). The same model can also be driven from
outside, step by step:

```matlab
sm = s.simulation(Initial = x0, Step = 1e-3);
for k = 1:1000
    [~, y] = sm.outputs();                  % the outputs now (vector, order of s.OutputName)
    sm.update(myController(sm.time(), y));  % hold the inputs for one step and advance
end
```

In Simulink, the model is a block: add a *MATLAB System* block with System object `fmbd.Plant`, set
*Simulate using* to *Interpreted execution*, and set its parameters `Model = s`, `Initial = x0` and
`Step`. Its input is the inputs (order of `s.InputName`) and its output the outputs (order of
`s.OutputName`). The block is discrete with sample time `Step`, and holds each input for one step
(no direct feedthrough, so no algebraic loops), as `simulate` does. Controllers, filters and
trajectories are then built in Simulink, continuous or at the sample rate of the real controller.

For linear control design, `s.statespace(x0, Format = "ss")` gives a model for Simulink's *LTI
System* block.

`simulate` probes `Input` once at the start for its gains on the position and velocity outputs,
and applies that linear part without delay, inside the implicit step, like a spring and damper. A
stiff controller then doesn't limit `Step`, while `Input` remains any function, called once per
step. The probe calls `Input` a few times at the start time, so use `t` (not a call counter) for
references. `Feedback = "off"` applies all feedback one step late, as a sampled controller does; a
stiff feedback (a large derivative gain on a light motor) then needs roughly `Step < 2*J/KD`, with
`J` the inertia the motor feels at high frequency. `simulation(Feedback = D)` takes the gains
`D = du/dy` directly; the Simulink block applies feedback one step late.

## Speed: the C++ kernel
The time step of `simulate`, and the forces and constraints of `equilibrium` and `linearize`, can
run in C++. Get the kernel once:

```matlab
fmbd.buildKernel
```

With a C++ compiler set up for MATLAB (`mex -setup C++`: gcc on Linux, Xcode on macOS, MinGW-w64
from the Add-On Explorer or Visual Studio on Windows) this compiles `+fmbd/src/fmbdKernel.cpp`.
Without one, it downloads the prebuilt kernel for your platform from the
[`kernel` release](https://github.com/BJCaasenbrood/fmbd/releases/tag/kernel) (built by CI with
MATLAB R2024a for Windows, macOS and Linux). `fmbd.buildKernel("compile")` or `"download"` chooses.

Systems then use it automatically (`s.Engine = "auto"`), with the same results as the MATLAB code;
tutorial 1 simulates about 13 times faster. `s.Engine = "matlab"` or `"cpp"` chooses one. The
MATLAB functions remain the reference; get the kernel again after updating fmbd.

## Installing Gmsh
fmbd calls the Gmsh executable (version 4). It uses `$GMSH` if that is set, and otherwise `gmsh`
on the PATH.

- Windows: download the 64-bit zip from https://gmsh.info, unzip it, and set
  `setenv('GMSH', 'C:\path\to\gmsh-4.x.x-Windows64\gmsh.exe')`.
- Linux: `sudo apt install gmsh`, or the binary from gmsh.info. MATLAB's own `libstdc++` is kept
  away from Gmsh automatically.

Put the `setenv` line in your `startup.m`, and check the setup with `fmbd.gmsh('--version')`.

## Getting started
The [`tutorials`](tutorials/README.md) folder has nine scripts that build up from a first model
to elastic bodies in motion and control. The [`examples`](examples) folder has three complete models: an STL
assembly with a rigid payload, a two-link arm at several poses, and a parallel leaf-spring guide.
All functions have help text, e.g. `help fmbd.System/simulate`.

fmbd needs MATLAB R2022a or later and Gmsh 4.

## License
MIT, see [`LICENSE`](LICENSE).
