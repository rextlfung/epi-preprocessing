function cfg = set_seq_paths(cfg, seqname)
%SET_SEQ_PATHS  Populate cfg.seqname and all per-sequence cfg.fn.* fields.
%
%   cfg = set_seq_paths(cfg, seqname)
%
%   Called once per sequence in the batch loop of run_preprocessing.m, or directly when
%   running preprocess() on a single sequence.  cfg.fn.kxoe is initialized
%   with a placeholder (kxoe90.mat); preprocess() updates it after loading
%   params.m and Nx is known.
%
%   Inputs
%   ------
%   cfg      Session-level config struct (from config.m)
%   seqname  Single sequence name string, e.g. 'caipi'
%
%   Output
%   ------
%   cfg      Same struct with cfg.seqname and per-sequence cfg.fn.* populated

cfg.seqname     = seqname;
cfg.seqdir      = fullfile(cfg.datdir, 'seqs', seqname);
cfg.fn.params   = fullfile(cfg.seqdir, 'params.m');
cfg.fn.cal      = fullfile(cfg.datdir, 'scanarchives', [seqname '_cal.h5']);
cfg.fn.noise    = fullfile(cfg.datdir, 'scanarchives', [seqname '_noise.h5']);
cfg.fn.epi      = fullfile(cfg.datdir, 'scanarchives', [seqname '_epi.h5']);
cfg.fn.kxoe     = fullfile(cfg.seqdir, 'kxoe90.mat');
cfg.fn.samp_log = fullfile(cfg.seqdir, 'samp_locs.mat');
cfg.fn.recon    = fullfile(cfg.datdir, 'recon', [seqname '_epi_zf.mat']);
