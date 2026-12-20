classdef Plant < matlab.System
%PLANT An fmbd system as a Simulink block.
%   In Simulink, add a "MATLAB System" block with System object name
%   fmbd.Plant and set "Simulate using" to "Interpreted execution". Its
%   parameters:
%     Model    the fmbd.System, e.g. a (a variable in the workspace)
%     Initial  start state, e.g. x0 = a.equilibrium() ([] = initial configuration)
%     Step     time step of the integration = sample time of the block (s)
%     Rho      numerical damping, 0..1 (default 0.8)
%     Tol      Newton tolerance (default 1e-8)
%   Input: the inputs u, in the order of Model.InputName. Output: the
%   outputs y, in the order of Model.OutputName. The output at a sample is
%   the state at that time; the input is held during the step after it (no
%   direct feedthrough, so a controller around the block forms no algebraic
%   loop). This is how simulate applies Input = f(t, y), so a controller in
%   Simulink and the same controller in simulate give the same result.
%
%   In MATLAB, y = plant(u) returns the outputs now and then advances one
%   step with the inputs u; x = plant.State gives the state now (one step of
%   simulate's x, e.g. to record it for animate). For a controller loop in
%   MATLAB, use System.simulation directly, so the inputs can follow the outputs
%   of the same step (as in Simulink):
%     sm = a.simulation(Initial = x0, Step = 2e-4);
%     for k = 1:1000
%         [~, y] = sm.outputs();
%         sm.update(myController(sm.time(), y));
%     end

    properties (Nontunable)
        Model = []                  % fmbd.System
        Initial = []                % start state ([] = initial configuration)
        Step (1,1) double {mustBePositive} = 1e-3   % time step = sample time (s)
        Rho (1,1) double {mustBeInRange(Rho, 0, 1)} = 0.8
        Tol (1,1) double {mustBePositive} = 1e-8
    end

    properties (Dependent, SetAccess = private)
        State                       % the state now
    end

    properties (Access = private)
        sm                         % the running simulation (see System.simulation)
    end

    methods
        function obj = Plant(varargin)
            setProperties(obj, nargin, varargin{:});
        end

        function x = get.State(obj)
            assert(~isempty(obj.sm), 'fmbd:Plant', 'Run the plant first.');
            x = obj.sm.state();
        end
    end

    methods (Access = protected)
        function setupImpl(obj)
            assert(isa(obj.Model, 'fmbd.System'), 'fmbd:Plant', 'Model must be an fmbd.System.');
        end

        function resetImpl(obj)
            initial = obj.Initial;
            if isempty(initial), initial = struct([]); end
            obj.sm = obj.Model.simulation(Step = obj.Step, Initial = initial, Rho = obj.Rho, Tol = obj.Tol);
        end

        function y = outputImpl(obj, ~)
            [~, y] = obj.sm.outputs();
        end

        function updateImpl(obj, u)
            obj.sm.update(u);
        end

        function releaseImpl(obj)
            obj.sm = [];
        end

        function validateInputsImpl(obj, u)
            nIn = numel(obj.Model.InputName);
            assert(numel(u) == nIn, 'fmbd:Plant', '%d input value(s) expected (%s).', ...
                   nIn, strjoin(obj.Model.InputName, ', '));
        end

        % Simulink: one input, one output vector, discrete with sample time Step
        function flag = isInputDirectFeedthroughImpl(~, ~)
            flag = false;
        end

        function sz = getOutputSizeImpl(obj)
            sz = [numel(obj.Model.OutputName), 1];
        end

        function type = getOutputDataTypeImpl(~)
            type = 'double';
        end

        function flag = isOutputComplexImpl(~)
            flag = false;
        end

        function flag = isOutputFixedSizeImpl(~)
            flag = true;
        end

        function sts = getSampleTimeImpl(obj)
            sts = createSampleTime(obj, 'Type', 'Discrete', 'SampleTime', obj.Step);
        end
    end
end
