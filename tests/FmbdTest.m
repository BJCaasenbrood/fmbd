classdef FmbdTest < matlab.unittest.TestCase
%FMBDTEST The verification checks of testFmbd as a unit test, for runtests
%   and code coverage, e.g. results = runtests('tests/FmbdTest.m').
%   Requires Gmsh (see fmbd.meshSTL). testFmbd prints one line per check
%   and fails when any check fails.
    methods (Test)
        function allChecks(~)
            testFmbd();
        end
    end
end
