function buildKernel()
%BUILDKERNEL Compile the C++ kernel of fmbd.System (fmbdKernel).
%   fmbd.buildKernel() compiles +fmbd/src/fmbdKernel.cpp into a MEX file
%   next to the private functions of System. Systems then evaluate their
%   forces, constraints and outputs in C++ (see the Engine option of
%   fmbd.System); without it they use the MATLAB code, with the same results.
%   Needs a C++ compiler set up for MATLAB (mex -setup C++): gcc on Linux,
%   Xcode on macOS, MinGW-w64 (Add-On Explorer) or Visual Studio on Windows.
    here = fileparts(mfilename('fullpath'));
    src = fullfile(here, 'src', 'fmbdKernel.cpp');
    out = fullfile(here, '@System', 'private');
    flags = {'-R2018a', '-O', '-outdir', out};
    if ~ispc, flags = [flags, {'CXXFLAGS=$CXXFLAGS -std=c++17', 'CXXOPTIMFLAGS=-O3 -DNDEBUG'}]; end
    if isunix && ~ismac
        % MATLAB loads its own, older libstdc++, so link the compiler's
        % statically (mex itself adds -lstdc++ in LINKLIBS)
        lib = fullfile(matlabroot, 'bin', computer('arch'));
        flags = [flags, {'LDFLAGS=$LDFLAGS -static-libstdc++ -static-libgcc', ...
                 sprintf('LINKLIBS=-Wl,-rpath-link,%s -L"%s" -lmx -lmex -lm', lib, lib)}];
    end
    mex(flags{:}, src);
    clear('fmbdKernel'); % pick up the new binary
    fprintf('Built %s\n', fullfile(out, ['fmbdKernel.' mexext]));
end
