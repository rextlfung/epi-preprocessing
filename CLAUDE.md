# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Running the pipeline

All commands are run inside MATLAB (no shell build/test system).

**Stage 1 — preprocessing (raw k-space → zero-filled volume):**
```matlab
setup                    % once per session: paths + dependency check (setup(true) clones TOPPE/hmriutils)
run_preprocessing        % or run_preprocessing(cfg)
```

**Stage 2 — reconstruction (choose one):**
```matlab
run_bart        % L1-wavelet + TV SENSE via BART pics
run_cg_sense    % Custom CG-SENSE (no BART dependency)
run_rss         % Root-sum-of-squares (no smaps, no BART)
```

**Single sequence, ad-hoc:**
```matlab
cfg = config();
cfg_seq = set_seq_paths(cfg, 'caipi');
preprocess(cfg_seq);
```

**Batch run without blocking windows** — set `cfg.interactive = false` in `config.m` (or `config_local.m`) before running.

## Architecture

### Two-stage pipeline

```
config.m  →  run_preprocessing.m  →  preprocess.m              (Stage 1)
                                          ↓
                                  <seqname>_epi_zf.mat
                                          ↓
                    run_bart.m  /  run_cg_sense.m  /  run_rss.m  (Stage 2)
                                          ↓ (all delegate to recon_frames.m)
                                  <seqname>_recon_*.mat
```

Stage 1 is compute- and I/O-heavy (whitening, coil compression, NUFFT gridding). Stage 2 is iterative reconstruction; both stages support `parfor` parallelism at the frame level via `cfg.useParfor`.

`recon_frames.m` contains the shared Stage 2 logic: load/compute smaps, stream k-space, run the parfor loop, and return `[img, seq_params, runtime_s]`. Each Stage 2 script sets up a reconstruction function handle and calls `recon_frames`, then saves a `.mat` file (v7.3) with the complex image and all reconstruction parameters. The `.mat` is named after the method and key hyperparameters (e.g. `<seqname>_recon_bart_l1_r0.0050_tv_r0.0050.mat`).

### cfg struct

`config.m` is a function `cfg = config()` returning a single struct that carries all parameters; it ends by running the git-ignored `config_local.m` (if present) so machine-specific values (`datdir`, `seqnames`, `delay`, `addpaths`) stay out of version control. Do not call it as a script or `run('config.m')`. The `run_*` drivers are functions taking an optional `cfg` (default `config()`) and call `setup()` first. `set_seq_paths(cfg, seqname)` adds per-sequence fields (`cfg.seqname`, `cfg.seqdir`, `cfg.fn.*`) and returns the augmented struct. Build paths with `fullfile`, never string concatenation, so `cfg.datdir` works with or without a trailing separator.

`params.m` is **not in this repo** — it lives under `<datdir>/seqs/<seqname>/params.m` and is loaded at runtime via `run(cfg.fn.params)`. It dumps MRI system and sequence scalars (e.g., `Nx`, `Ny`, `Nz`, `ETL`, `R`, `fov`, `volumeTR`) directly into the caller's workspace, not into `cfg`.

### Memory strategy in preprocess.m

`ksp_gre` and `ksp_epi_raw` are never in memory simultaneously — `ksp_gre` is cleared before EPI data is loaded. The zero-filled output `ksp_epi_zf` is written frame-by-frame using `matfile` so the full time series is never allocated. Stage 2 scripts use `matfile` to stream frames during reconstruction for the same reason.

`preprocess.m` writes `last_completed_frame` to the output matfile after each frame. On restart, it detects this checkpoint and skips already-processed frames instead of starting over.

### Coil compression

`Nvcoils` is selected automatically from the eigenvalue spectrum of the whitened GRE covariance: components are kept until cumulative variance ≥ `cfg.cc_energy_thresh`, subject to a minimum of `2R`. The compression matrix (`cc_matrix`) is computed once from GRE and applied consistently to calibration and EPI data via BART `ccapply`.

Sensitivity maps are cached per-sequence in `recon/smaps_<seqname>_<method>.mat` (scoped by sequence name so sequences with different acquisition grids never share a cache entry). `preprocess.m` saves the fully post-processed `smaps` variable (alongside `smaps_raw` and `emaps`). `recon_frames.m` loads `smaps` directly when it is present, skipping `process_smaps`; it falls back to reprocessing `smaps_raw`/`emaps` for legacy cache files that predate this convention. Smaps are recomputed from scratch only when the file is missing or `Nvcoils` has changed.

### Parallelism

Both Stage 2 scripts use `parfor (frame = 1:Nframes, Nworkers)`. `Nworkers` is set to `Inf` (full pool) when `cfg.useParfor = true`, or `0` (serial) when false. The full k-space array is loaded before the `parfor` loop so workers receive array slices rather than a `matfile` handle.

`cfg.Nframes` acts as an upper cap: `recon_frames.m` reconstructs `min(cfg.Nframes, actual_frames_in_file)` frames. Geometry scalars (`fov`, `volumeTR`, etc.) are sourced from `params.m` and returned in `seq_params` for the caller to bundle into the output `.mat`.

### Interactive / batch mode

`cfg.interactive = false` suppresses all blocking calls: `interactive4D`, the eigenvalue spectrum figure, and the odd/even phase difference plot (passed as `cfg.showEPIphaseDiff && cfg.interactive` to `getoephase`). Set this flag for any non-interactive or parallel run.

## External dependencies

| Library | Required for |
|---|---|
| [BART](https://mrirecon.github.io/bart/) | ESPIRiT smaps, coil compression, `run_bart.m` |
| [Orchestra](https://github.com/rextlfung/orchestra) *(private)* | Reading GE ScanArchive `.h5` files |
| [hmriutils](https://github.com/HarmonizedMRI/utils) (`+hmriutils` package) | EPI NUFFT gridding, odd/even phase correction |
| [TOPPE](https://github.com/toppeMRI/toppe) | GE sequence params (`ift3`) |
| [Pulseq](https://github.com/pulseq/pulseq) | Siemens sequence params |

`setup.m` finds TOPPE and hmriutils (`setup(true)` clones them into `deps/`). BART, Orchestra and PISCO are only reported; add Orchestra's folder via `cfg.addpaths` in `config_local.m`. `util/` holds `makeSmaps.m`, `orc_read.m` and `interactive4D.m` (formerly in the private `myFuncs` repo).

## Expected data layout

```
<datdir>/
├── scanarchives/
│   ├── gre.h5
│   ├── <seqname>_noise.h5
│   ├── <seqname>_cal.h5
│   └── <seqname>_epi.h5
├── seqs/<seqname>/
│   ├── params.m          # loaded at runtime; not in repo
│   ├── kxoe<Nx>.mat      # kx trajectory for odd/even readouts
│   └── samp_locs.mat     # random sampling schedule
└── recon/                # created by pipeline
    ├── gre.mat
    ├── smaps_<method>.mat
    ├── <seqname>_epi_zf.mat
    └── basic/
        └── <seqname>_recon_*.mat
```
