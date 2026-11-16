function check_Ehr_continuity(id, MATCH_OVERRIDE)
% Check and visualize continuity of (Eh/r0) between large vessels and ST at terminal boundaries.
% id             : network id used in stiffness_<id>.txt and STpars_<id>.txt
% MATCH_OVERRIDE : true/false. If true, we enforce fs = f at the boundary (like your C++ toggle)

if nargin < 1, id = 1003; end
if nargin < 2, MATCH_OVERRIDE = false; end

%% ---------- Load inputs (match your C++ I/O) ----------
dims   = readmatrix('Dimensions.txt');          % [Length, Rin, Rout] per vessel
termID = readmatrix('terminal_vessels.txt');    % vector of terminal vessel indices
stiff  = readmatrix(sprintf('stiffness_%d.txt', id));  % per-vessel [f1 f2 f3]
ST     = readmatrix(sprintf('STpars_%d.txt', id));     % per-terminal [ST1 ST2 lrr rm fs1 fs2 fs3]

% Sanity
assert(size(dims,2)  >= 3, 'Dimensions.txt must have 3 columns: [L Rin Rout]')
assert(size(stiff,2) >= 3, 'stiffness_%d.txt must have 3 columns [f1 f2 f3]', id);
assert(size(ST,2)    >= 7, 'STpars_%d.txt must have 7 columns [... fs1 fs2 fs3]', id);

% Helpful handles
Eh_over_r = @(p, r) (p(1).*exp(-p(2).*r) + p(3)) ./ r;            % (Eh)/r
dEhdr = @(p, r) ( r.*(-p(1).*p(2).*exp(-p(2).*r)) - (p(1).*exp(-p(2).*r)+p(3)) ) ./ (r.^2);
%            d/dr [ (Eh)/r ] = [ r*(Eh)' - (Eh) ] / r^2

%% ---------- Loop through terminal vessels ----------
nT = numel(termID);
results = zeros(nT, 6); % [vessel_i, rt, Ehr_large_rt, Ehr_small_rt, val_rel_err(%), slope_rel_err(%)]
fprintf('\n--- Continuity check for (Eh/r0) at terminal boundaries ---\n');

for k = 1:nT
    i  = termID(k);                         % terminal vessel index
    rt = dims(i+1,3);                         % boundary radius at entrance to terminal (Rin)
    f  = stiff(i, 1:3);                     % large-vessel params for this vessel
    fs = ST(k, 5:7);                        % small-vessel params from k-th terminal row

    if MATCH_OVERRIDE
        fs = f;                             % emulate your C++ boundary override
    end

    % Values at the boundary
    EhrL = Eh_over_r(f,  rt);
    EhrS = Eh_over_r(fs, rt);

    % Slopes at the boundary
    dL = dEhdr(f,  rt);
    dS = dEhdr(fs, rt);

    % Relative mismatches (percent)
    val_rel = 100 * abs(EhrL - EhrS) / max(1e-12, abs(EhrL));
    slo_rel = 100 * abs(dL   - dS)   / max(1e-12, abs(dL));

    results(k,:) = [i, rt, EhrL, EhrS, val_rel, slo_rel];

    % ---------- Plot a small window around rt ----------
    dr = max(0.02*rt, 1e-3);           % small plotting window
    rL = linspace(max(rt-3*dr, rt*0.5), rt, 200);     % approach from the large side
    rS = linspace(rt, rt+3*dr, 200);                   % go into small-vessel side

    figure('Color','w'); hold on; box on;
    plot(rL, Eh_over_r(f,  rL), 'LineWidth', 2);      % large side
    plot(rS, Eh_over_r(fs, rS), 'LineWidth', 2);      % small side
    plot(rt, EhrL, 'o', 'MarkerSize', 7, 'LineWidth', 1.5);  % boundary markers
    plot(rt, EhrS, 'x', 'MarkerSize', 8, 'LineWidth', 1.5);

    xlabel('r_0 (cm)');
    ylabel('(E h)/r_0');
    title(sprintf('Terminal vessel %d  |  r_t = %.4g cm  |  rel. value err = %.3g%%', ...
                  i, rt, val_rel));
    legend({'Large side', 'Small side', '(Large) @ r_t', '(Small) @ r_t'}, 'Location','best');
    grid on;

    % Save each plot
    outname = sprintf('Ehr_continuity_term%03d.png', i);
    exportgraphics(gca, outname, 'Resolution', 200);
    fprintf('Saved %s\n', outname);
end

%% ---------- Print summary table ----------
T = array2table(results, ...
    'VariableNames', {'vessel_i','rt', 'Ehr_large_rt', 'Ehr_small_rt', ...
                      'rel_err_value_pct', 'rel_err_slope_pct'});
disp(T);

% Also write to CSV for your records
writetable(T, 'Ehr_continuity_summary.csv');
fprintf('\nSummary written to Ehr_continuity_summary.csv\n');

end
