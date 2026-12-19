# MATLAB / GNU Octave checks

```matlab
run_all                          % all 20 scripts, about 2 minutes
run_all_quick = true; run_all    % without s10 and s15
s07_premetric_lorentz            % any script can also be run alone (after addpath common)
s19_ntoys = 4000; s19_lhc_dilepton_cms   % with pseudo-experiments (about 30 minutes)
```

* Base MATLAB only (R2016b or later) or GNU Octave 7 or later; no toolboxes.
* `common/` holds one function per file; scripts have no local functions, so
  the same files run in both environments.
* `check(name, computed, expected, tol)` prints `[PASS]` or `[FAIL]` with the
  computed value, the manuscript value and the tolerance, and records the result.
* `results.txt` is the log of the last full run (GNU Octave, version 11.3.0: 244 checks,
  244 passed; the pseudo-experiments of s19 are not part of run_all). `run_all` starts
  a fresh log each time.
* Inputs are read from `../data/` (see `../data/SOURCES.md`).

In Octave, quadgk may warn about accuracy in `s06`; the checks are not affected.
To silence it: `warning('off', 'Octave:quadgk-warning')`.
