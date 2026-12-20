function output(s, name, id, sel, dirs, opts)
%OUTPUT Add a named output.
%   s.output(name, id, sel, dirs) measures joint coordinates, reference-point
%   coordinates or the mean displacement of a node set, selected as in input.
%   Rotations (dirs 4:6) are continuous over turns: of a joint, the twist
%   about its axis (Axis/Frame) and the tilt about x and y; of a body or
%   coupling, the angle about world x, y or z (meant for turns mainly about
%   that axis).
%   Option Type: 'displacement' (default), 'velocity' or 'acceleration'.
    arguments
        s
        name (1,:) char
        id
        sel = []
        dirs = []
        opts.Type (1,:) char {mustBeMember(opts.Type, {'displacement', 'velocity', 'acceleration'})} = 'displacement'
    end
    s.Outputs = [s.Outputs, signalSpec(s, name, id, sel, dirs, opts.Type)];
    s.built = false;
end
