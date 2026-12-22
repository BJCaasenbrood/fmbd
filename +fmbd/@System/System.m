classdef System < handle
%SYSTEM Flexible multibody system: rigid and elastic bodies, joints, inputs.
%   s = fmbd.System(Gravity = [0 0 -9.81]);
%   s.add(fmbd.Body.rigid('link.stl', 7850, Scale = 1e-3));
%   s.add(fmbd.Body.elastic('tool.stl', alu, Size = 3, Modes = 10));
%   s.joint('ground', 'link', 'revolute', Name = 'shoulder', Position = 0.5);
%   s.joint('link', s.couple('tool', @(X) X(:,1) < 0.201), 'fixed');
%   s.input('tau', 'shoulder');  s.output('th', 'shoulder');
%   [t, y, x] = s.simulate([0 1], Input = @(t, y) 20*(1 - y.th));
%   s.animate(t, x);
%
%   Bodies have a moving frame; rigid bodies use the COM frame, elastic
%   bodies use the first coupling frame. Joints and supports impose exact
%   nonlinear constraints with Lagrange multipliers. Large rotations are
%   exact; deformation is linear.
%
%   Elastic bodies tied together are reduced as one group; a fixed group is
%   grounded. Rigid bodies joined by fixed joints move as one unit, and a
%   rigid unit fixed to the ground has no coordinates (exact, fewer unknowns). Bodies are defined in a relaxed reference; elastic bodies start
%   undeformed.
%
%   A controller outside simulate: s.simulation advances the model one step at
%   a time, and fmbd.Plant makes it a Simulink block.
%
%   Engine: "auto" (default) evaluates forces, constraints and outputs with
%   the C++ kernel when it is built (fmbd.buildKernel), else in MATLAB;
%   "cpp" or "matlab" choose one. Both give the same results.
%
%   Theory and notation: paper.md.

properties
    Gravity (1,3) double = [0 0 0] % gravity vector, e.g. [0 0 -9.81]
    Engine (1,1) string {mustBeMember(Engine, ["auto", "cpp", "matlab"])} = "auto" % C++ kernel or MATLAB
end

properties (SetAccess = private)
    Bodies = {} % fmbd.Body handles
    Refs = struct('Name', {}, 'body', {}, 'nodes', {}, 'x', {}) % reference points
    Joints = struct('Name', {}, 'A', {}, 'B', {}, 'p', {}, 'R', {}, 'free', {}, 'k', {}, ...
                    'damp', {}, 'position', {}, 'velocity', {})
    Transmissions = struct('Name', {}, 'terms', {}, 'coef', {}, 'k', {}, 'damp', {})
    Ties = struct('master', {}, 'slave', {}, 'snodes', {}, 'mnodes', {}, 'N', {}, 'n', {}, 'A', {}, 'k', {})
    Fixes = struct('kind', {}, 'idx', {}, 'dirs', {}, 'nodes', {})
    Inputs = struct('Name', {}, 'kind', {}, 'idx', {}, 'dir', {}, 'nodes', {}, 'type', {})
    Outputs = struct('Name', {}, 'kind', {}, 'idx', {}, 'dir', {}, 'nodes', {}, 'type', {})
end

properties (Dependent)
    InputName % input signal names, in the order of simulate's Input
    OutputName % output signal names
    nDof % number of velocities (6 per body + elastic modes)
end

properties (Access = private)
    built = false
    units % units (rigid bodies, elastic groups): elastic, m, J, c0, Xl, ne, Phi,
            % Q, s, CR, Kc, Dc, Mee, Psi, cpl, cols, ecols, frozen (fixed
            % to the ground: no columns)
    bodyUnit % unit of each body
    bodyOffset % node offset of each body in its unit
    bodyCenter % centre of mass of each rigid body in its unit frame (3 x bodies)
    anchors % anchors (body frames, couplings): body, frame, x0, Psi
    refFrames % reference points: anchor, s (offset in the anchor frame), x0
    jointFrames % joints and ground supports: A, B (anchors), a, b, QA, QB, free, k, c
    locks % supported joint coordinates: joint, dir, value
    transData % transmissions: terms (kind, idx, dir), coef, k, c
    nodeSets % node-set signals: body, u0, Phi, x0
    inSignals % input signals: kind, idx, dir
    outSignals % output signals: kind, idx, dir, type
    nv = 0 % number of velocities
    q0 % initial configuration: r (3 x nb), R (3 x 3 x nb), e
    nu0 % initial velocities
    keepRows % independent constraint rows
    kinCache = [] % joint kinematics at the last configuration (jointKin)
    kernel = [] % packed model for the C++ kernel (pack), [] for MATLAB
    warm = [] % last build: model signature and configuration (start of the next pose solve)
end

methods
    function s = System(opts)
        arguments
            opts.Gravity (1,3) double = [0 0 0]
        end
        s.Gravity = opts.Gravity;
    end

    function set.Gravity(s, g)
        s.Gravity = g;
        s.built = false; %#ok<MCSUP> the packed model (C++ kernel) holds gravity
    end

    function set.Engine(s, engine)
        s.Engine = engine;
        s.built = false; %#ok<MCSUP> the next use chooses the engine again
    end

    function names = get.InputName(s),  names = {s.Inputs.Name}; end
    function names = get.OutputName(s), names = {s.Outputs.Name}; end
    function n = get.nDof(s),  build(s);  n = s.nv; end
end

% The other methods are the files in this folder (add, joint, simulate, ...);
% see methods(fmbd.System) and help fmbd.System/<method>.

end
