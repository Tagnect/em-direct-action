%RUN_ALL  Run every numerical check of the manuscript and summarize.
%   Works in MATLAB (R2016b or later, base product only) and GNU Octave (>= 7).
%   Usage, from this folder:   run_all            (all scripts)
%                              s19_ntoys = 4000; run_all   (also the pseudo-experiments
%                              of s19, about 30 minutes)
%                              run_all_quick = true; run_all   (skips the
%                              two slowest: s10 tails and s15 convergence)
%   Each line compares a computed value with the number printed in the
%   manuscript, within a stated tolerance. A summary and the list of
%   failures are printed at the end; results are saved in results.txt.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'common'));
global EMDA_RESULTS
EMDA_RESULTS = [];
if ~exist('run_all_quick', 'var'), run_all_quick = false; end
scripts = {'s01_fokker_basics', 's02_coverage_weight', 's03_mirrors', 's04_drexhage_fit', ...
           's05_optical_depths', 's06_free_field_and_sources', 's07_premetric_lorentz', ...
           's08_cherenkov_matter_cone', 's09_light_deflection', 's10_regge_wheeler_tails', ...
           's11_axion_skewon', 's12_linet_cross_force', 's13_gravity_estimates', ...
           's14_time_refraction', 's15_charge_sheets', 's16_kernel_split_near_zone', ...
           's17_finite_width_cone', 's18_opacity_weight', 's19_lhc_dilepton_cms', 's20_lhc_dilepton_atlas'};
if run_all_quick, scripts = setdiff(scripts, {'s10_regge_wheeler_tails', 's15_charge_sheets'}, 'stable'); end
EMDA_log = fullfile(here, 'results.txt');
if exist(EMDA_log, 'file'), delete(EMDA_log); end   % diary appends; start a fresh log
diary(EMDA_log);
EMDA_t0 = tic; EMDA_here = here; EMDA_scripts = scripts;
for EMDA_k = 1:numel(EMDA_scripts)
    try
        run(fullfile(EMDA_here, [EMDA_scripts{EMDA_k} '.m']));
    catch err
        fprintf('  [FAIL] %s stopped with an error: %s\n', EMDA_scripts{EMDA_k}, err.message);
        rec.name = [EMDA_scripts{EMDA_k} ' (error)']; rec.ok = false;
        if isempty(EMDA_RESULTS), EMDA_RESULTS = rec; else, EMDA_RESULTS(end+1) = rec; end
    end
end
ok = [EMDA_RESULTS.ok];
fprintf('\n==== %d checks, %d passed, %d failed (%.0f s) ====\n', numel(ok), sum(ok), sum(~ok), toc(EMDA_t0));
bad = find(~ok);
for k = bad, fprintf('  FAILED: %s\n', EMDA_RESULTS(k).name); end
diary off
