function ok = check(name, value, expected, tol)
%CHECK  Compare a computed value with the value printed in the manuscript.
%   ok = check(name, value, expected, tol) prints one PASS/FAIL line and
%   records the result in the global EMDA_RESULTS (read by run_all.m).
%   The test passes when every |value - expected| <= tol (tol may be a
%   scalar or have one entry per value).
global EMDA_RESULTS
value = double(value(:)); expected = double(expected(:)); tol = double(tol(:));
ok = all(abs(value - expected) <= tol);
if ok, st = 'PASS'; else, st = 'FAIL'; end
fprintf('  [%s] %-62s computed %s | manuscript %s | tol %s\n', st, name, ...
        fmt(value), fmt(expected), fmt(tol));
rec.name = name; rec.ok = ok;
if isempty(EMDA_RESULTS), EMDA_RESULTS = rec; else, EMDA_RESULTS(end+1) = rec; end
end

function s = fmt(x)
s = strtrim(sprintf('%.8g ', x));
end
