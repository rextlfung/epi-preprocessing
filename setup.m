function setup(installMissing)
%% setup  Add epi-preprocessing to the MATLAB path and check (optionally install) dependencies.
%
%   setup          % add paths, report anything missing
%   setup(true)    % also git-clone missing dependencies into ./deps and add them
%
% git is only needed when installMissing is true. BART, Orchestra and PISCO
% cannot be cloned-and-used automatically (BART needs a compiled binary,
% Orchestra is a private GE SDK) and are only reported.
% Record the versions you tested with in the README "Tested versions" table.

if nargin < 1, installMissing = false; end
root = fileparts(mfilename('fullpath'));
addpath(root, fullfile(root, 'util'));

% name, probe (must resolve once installed), clone URL, subfolder of the clone to add
req = {
    'TOPPE',     'toppe.utils.ift3',          'https://github.com/toppeMRI/toppe.git',         ''
    'hmriutils', 'hmriutils.epi.getoephase',  'https://github.com/HarmonizedMRI/utils.git',    ''   % package folder +hmriutils is at the repo root
};
% name, probe, where to get it, needed when
opt = {
    'BART',      'bart',                              'https://mrirecon.github.io/bart/',            'always (ESPIRiT smaps, coil compression, run_bart.m)'
    'Orchestra', 'GERecon',                           'GE Orchestra SDK (private)',                  'cfg.useOrchestra = true (reading ScanArchive .h5)'
    'PISCO',     'PISCO_sensitivity_map_estimation',  'https://github.com/ralobos/PISCO',            'cfg.SENSEmethod = ''pisco'''
};

missing = find_missing(req);
if ~isempty(missing) && installMissing
    depDir = fullfile(root, 'deps');
    if ~isfolder(depDir), mkdir(depDir); end
    for i = 1:size(missing, 1)
        url = missing{i,3};
        [~, repo] = fileparts(regexprep(url, '\.git$', ''));
        target = fullfile(depDir, repo);
        if ~isfolder(target)
            fprintf('Cloning %s ...\n', url);
            [st, msg] = system(sprintf('git clone --depth 1 "%s" "%s"', url, target));
            if st ~= 0, error('setup:clone', 'git clone failed: %s', msg); end
        end
        addpath(fullfile(target, missing{i,4}));   % packages (+toppe, +hmriutils) sit at the clone root
    end
    missing = find_missing(req);
end

if isempty(missing)
    fprintf('epi-preprocessing setup OK: required dependencies found.\n');
else
    fprintf(2, 'Missing required dependencies:\n');
    for i = 1:size(missing, 1)
        fprintf(2, '  %-10s (needs %s)  %s\n', missing{i,1}, missing{i,2}, missing{i,3});
    end
    error('setup:missingDeps', ['Install the dependencies above, or run setup(true) ' ...
        'to clone them into %s.'], fullfile(root, 'deps'));
end

notFound = find_missing(opt);
for i = 1:size(notFound, 1)
    fprintf('Note: %s not found on the path (%s). Needed for: %s\n', ...
        notFound{i,1}, notFound{i,3}, notFound{i,4});
end
end

function m = find_missing(deps)
m = deps(false(size(deps,1),1), :);
for i = 1:size(deps, 1)
    if isempty(which(deps{i,2}))
        m(end+1,:) = deps(i,:); %#ok<AGROW>
    end
end
end
