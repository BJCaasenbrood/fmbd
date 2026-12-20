function P = pack(s)
% The compiled model as plain numeric arrays, for the C++ kernel
% (fmbdKernel, see fmbd.buildKernel). Indices stay 1-based, 0 is the
% ground. Data whose size differs per unit, anchor or node set (inertia
% invariants, mode shapes) is stored flat in *Data with offsets *Off.
    P = struct('nv', s.nv, 'g', s.Gravity(:));

    % units: rigid (m, J) or elastic (inertia invariants, Kc, Dc)
    U = s.units;
    nU = numel(U);
    P.uElastic = double([U.elastic]);
    P.uM = double([U.m]);
    P.uCol = arrayfun(@(B) sum(B.cols(1:min(1, end))), U); % 0: frozen (no columns)
    P.uNe = double([U.ne]);
    P.uECol = zeros(1, nU);
    P.uJ = zeros(3, 3, nU);
    P.uOff = zeros(1, nU);
    data = cell(nU, 1);
    used = 0;
    for i = 1:nU
        B = U(i);
        if B.ne > 0, P.uECol(i) = B.ecols(1); end
        if B.elastic
            data{i} = [B.s(:); B.Q9(:); B.CRx(:); B.Qaz(:); B.Qju(:); B.Qjz(:); ...
                       B.Mee(:); B.Kc(:); B.Dc(:)];
            P.uOff(i) = used;
            used = used + numel(data{i});
        else
            P.uJ(:,:,i) = B.J;
        end
    end
    P.uData = full(vertcat(data{:}, zeros(0, 1)));

    % anchors: unit frames and couplings (Psi: 6 x ne)
    A = s.anchors;
    P.aBody = double([A.body]);
    P.aFrame = double([A.frame]);
    P.aX0 = reshape([A.x0], 3, []);
    [P.aOff, P.aData] = flat(arrayfun(@(a) a.Psi(:), A, 'UniformOutput', false));

    % joints (incl. supports): anchors, points, frames, springs, rotation pairs
    J = s.jointFrames;
    nJ = numel(J);
    P.jA = double([J.A]);
    P.jB = double([J.B]);
    P.ja = reshape([J.a], 3, nJ);
    P.jb = reshape([J.b], 3, nJ);
    P.jQA = reshape([J.QA], 3, 3, nJ);
    P.jQB = reshape([J.QB], 3, 3, nJ);
    P.jFree = double(reshape([J.free], 6, nJ));
    P.jK = reshape([J.k], 6, nJ);
    P.jC = reshape([J.c], 6, nJ);
    P.jNp = arrayfun(@(j) size(j.pairs, 1), J);
    P.jPairs = zeros(2, 3, nJ);
    for j = 1:nJ
        P.jPairs(:, 1:P.jNp(j), j) = J(j).pairs';
    end

    % reference points and node sets
    R = s.refFrames;
    P.rAnchor = double([R.anchor]);
    P.rS = reshape([R.s], 3, []);
    P.rX0 = reshape([R.x0], 3, []);
    N = s.nodeSets;
    P.nBody = double([N.body]);
    P.nU0 = reshape([N.u0], 3, []);
    P.nX0 = reshape([N.x0], 3, []);
    [P.nOff, P.nData] = flat(arrayfun(@(n) n.Phi(:), N, 'UniformOutput', false));

    % transmissions (k = NaN: rigid) with their terms
    T = s.transData;
    P.tK = arrayfun(@(t) emptyToNaN(t.k), T);
    P.tC = double([T.c]);
    P.tN = arrayfun(@(t) numel(t.terms), T);
    P.tStart = cumsum([0, P.tN(1:end-1)]);
    terms = struct('kind', {}, 'idx', {}, 'dir', {});
    for t = T, terms = [terms, t.terms(:)']; end %#ok<AGROW>
    P.tmKind = kindCode({terms.kind});
    P.tmIdx = double([terms.idx]);
    P.tmDir = double([terms.dir]);
    P.tmCoef = cell2mat(arrayfun(@(t) double(t.coef(:)'), T, 'UniformOutput', false));
    if isempty(T), P.tStart = zeros(1, 0); P.tmCoef = zeros(1, 0); end

    % supported joint coordinates and independent constraint rows
    L = s.locks;
    P.lJoint = double([L.joint]);
    P.lDir = double([L.dir]);
    P.lValue = double([L.value]);
    P.keep = double(s.keepRows(:)');

    % signals
    P.inKind = kindCode({s.inSignals.kind});
    P.inIdx = double([s.inSignals.idx]);
    P.inDir = double([s.inSignals.dir]);
    P.outKind = kindCode({s.outSignals.kind});
    P.outIdx = double([s.outSignals.idx]);
    P.outDir = double([s.outSignals.dir]);
    P.outType = 1 + strcmp({s.outSignals.type}, 'velocity') + 2*strcmp({s.outSignals.type}, 'acceleration');
end

function [off, data] = flat(parts)
% Concatenate column vectors, with the 0-based offset of each.
    n = cellfun(@numel, parts);
    off = cumsum([0, n(1:end-1)]);
    if isempty(parts), off = zeros(1, 0); end
    data = full(vertcat(parts{:}, zeros(0, 1)));
end

function v = emptyToNaN(k)
    v = NaN;
    if ~isempty(k), v = k; end
end

function c = kindCode(kinds)
% joint = 1, reference point = 2, node set = 3
    c = 1*strcmp(kinds, 'joint') + 2*strcmp(kinds, 'ref') + 3*strcmp(kinds, 'node');
end
