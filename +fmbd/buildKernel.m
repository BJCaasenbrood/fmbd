function buildKernel(mode)
%BUILDKERNEL Compile, or download, the C++ kernel of fmbd.System.
%   fmbd.buildKernel() compiles +fmbd/src/fmbdKernel.cpp into a MEX file
%   next to the private functions of System, with the C++ compiler set up
%   for MATLAB (mex -setup C++). Without a compiler, it downloads the
%   prebuilt kernel for this platform from the GitHub release "kernel"
%   (built by CI with MATLAB R2024a for Windows, macOS and Linux).
%   fmbd.buildKernel("compile") only compiles; fmbd.buildKernel("download")
%   only downloads.
%
%   Systems then evaluate their time steps in C++ (see the Engine option of
%   fmbd.System); without the kernel they use the MATLAB code, with the same
%   results. Compilers: gcc on Linux, Xcode on macOS, MinGW-w64 (Add-On
%   Explorer) or Visual Studio on Windows.
    arguments
        mode (1,1) string {mustBeMember(mode, ["auto", "compile", "download"])} = "auto"
    end
    here = fileparts(mfilename('fullpath'));
    out = fullfile(here, '@System', 'private');
    hasCompiler = ~isempty(mex.getCompilerConfigurations('C++', 'Selected'));
    if ~hasCompiler && mode ~= "download" && ~isempty(mex.getCompilerConfigurations('C++', 'Installed'))
        mex('-setup', 'C++'); % installed but not yet chosen (e.g. Visual Studio)
        hasCompiler = ~isempty(mex.getCompilerConfigurations('C++', 'Selected'));
    end
    if mode == "download" || (mode == "auto" && ~hasCompiler)
        download(out);
        return
    end
    assert(hasCompiler, 'fmbd:buildKernel', ['No C++ compiler is set up for MATLAB ' ...
           '(mex -setup C++); fmbd.buildKernel("download") gets a prebuilt kernel.']);

    src = fullfile(here, 'src', 'fmbdKernel.cpp');
    flags = {'-R2018a', '-O', '-outdir', out};
    if ~ispc, flags = [flags, {'CXXFLAGS=$CXXFLAGS -std=c++17', 'CXXOPTIMFLAGS=-O3 -DNDEBUG'}]; end
    if ismac % the kernel uses the C MEX interface (mexFunction): export its symbols
        maps = fullfile(matlabroot, 'extern', 'lib', computer('arch'));
        flags = [flags, {sprintf('LINKEXPORT=-Wl,-exported_symbols_list,"%s"', fullfile(maps, 'mexFunction.map')), ...
                 sprintf('LINKEXPORTVER=-Wl,-exported_symbols_list,"%s"', fullfile(maps, 'c_exportsmexfileversion.map'))}];
    end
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

function download(out)
% The prebuilt kernel for this platform from the GitHub release "kernel".
    file = ['fmbdKernel.' mexext];
    url = ['https://github.com/BJCaasenbrood/fmbd/releases/download/kernel/' file];
    fprintf('Downloading the prebuilt kernel %s\n', url);
    try
        websave(fullfile(out, file), url);
    catch err
        error('fmbd:buildKernel', ['Could not download %s (%s). Set up a C++ compiler ' ...
              '(mex -setup C++) and run fmbd.buildKernel("compile").'], url, err.message);
    end
    clear('fmbdKernel'); % pick up the new binary
    fprintf('Saved %s (built with MATLAB R2024a)\n', fullfile(out, file));
end
