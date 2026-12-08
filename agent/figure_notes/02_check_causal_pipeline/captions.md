# Figure captions

PDFs contain the plots. PNGs include the captions below.

## 00_model_truth

X drives Y in the linear and nonlinear systems, while the independent system has no link between X and Y. In each column the diagram shows the prescribed link and the curve below it shows the long-run mean of Y when X is held at the indicated value. The horizontal axis expresses X in units of its theoretical standard deviation. The response rises linearly in (a), levels off for large positive or negative X in (b), and stays at zero in (c). The model time step Δt is 20 years. The delay L in the coupled systems is 1 step. At each step X retains 96.1% of its previous value and Y retains 90.5%, giving intrinsic memory times of 500 and 200 years. The terms u and v are independent, zero-mean Gaussian disturbances. The per-step coupling c and Y’s memory determine the long-run gain K.

## 01_where_dating_error_falls

The shape of uncertainty describes how the size of the possible age error varies from younger to older samples. The experiment matches the overall calendar-age error of accepted chronologies to a 20-year root-mean-square (RMS) target. Each curve shows the local standard deviation used to draw a smooth age displacement directly from the true chronology. The four panels share a vertical scale and show the constant (C), linear (L), exponential (E) and localized (J) shapes of uncertainty. For J, uncertainty is zero outside three windows. Placements A and B put the same three windows at different ages. Older ages are at left throughout.

## 02_which_records_are_paired

The experiments compare 11 pairs of uncertainty shapes against a shared reference in which both records are accurately dated. Rows give the shape of uncertainty in X and columns give the shape in Y. Circles mark the five pairs used to compare shapes at a target root-mean-square (RMS) age error of 20 years per record. The same pairs are used to compare error magnitudes of 10, 20, 40 and 80 years RMS. JA and JB place three intervals of jitter at different ages. Diamonds compare pairs whose jitter intervals line up (JA/JA and JB/JB) with pairs whose intervals fall at different ages (JA/JB and JB/JA). Squares show which record has jitter when the other has constant uncertainty. A cell with two symbols enters both comparisons.

## 03_are_shapes_matched

Across the shapes of uncertainty, the dates used in the causal experiment have RMS errors of 19.65 to 20.02 years. The rows show four shapes of uncertainty, with the localized shape shown twice for window placements A and B. The dashed line marks the 20-year target per record. Each diamond summarizes the differences between assigned and true sample ages, squared and averaged over 29–1 kyr BP and across the age curves before taking the square root. The experiment uses 3 independent runs of each system. In each run we draw 10 chronologies for X and 10 for Y, giving 60 distinct chronologies per row. The linear, nonlinear and independent systems use the same dates for matching runs, so each chronology counts once.

## 04_direct_age_offsets

Each curve shows how far one draw shifts the samples in X or Y from their true ages. All accepted offset curves are shown for run 1. Each curve is a single smooth displacement added directly to the true dates. A positive value dates the sample too old. X and Y use independent random streams. Within a record, paired shape comparisons use the same sequence of proposed random curves; shape-specific rejection can change which proposals are accepted. Local peaks A and B occupy different windows. All panels use the same scale.

## 05_what_redating_does_to_a_record

Assigning new ages shifts the same X and Y observations horizontally along the time axis. Panel (a) shows X and panel (b) shows Y in run 1 of the linear system, from 29 to 1 kyr BP. The black line connects the original sample values at their true ages. Each light blue line connects those same values at the ages assigned by one draw, before interpolation onto the common grid. Each panel includes all 10 chronology draws for that record. X and Y receive independent draws with the constant shape of uncertainty and a 20-year RMS target per record. The curves largely overlap because these shifts occupy a small part of the 28,000-year interval.

## 06_how_far_records_drift_apart

The two panels show how far apart X and Y date samples from the same year and how often that gap exceeds the causal lag. Rows give the shape of uncertainty in X and Y. Localized A and B place three intervals of jitter at different ages. Panel (a) shows the root-mean-square (RMS) difference between assigned ages. With independent age errors of 20 years RMS per record, the expected gap is √(20² + 20²) ≈ 28.3 years (dashed line). Panel (b) shows the percentage of the 29–1 kyr BP interval for which the absolute age gap is greater than 20 years, the true X-to-Y lag in the coupled systems. We calculate this percentage for each paired chronology draw and average over draws and runs. The three simulated systems share these dates, so each draw counts once.

## 07_shape_recovery

Each cell counts how often a method recovered exactly the simulated relationship between X and Y. Read each cell as exact recoveries divided by all cases requested for that method, row and simulated system. All three panels use the same color scale from blue (0% exact recovery) through light gray (50%) to red (100%). In (a) and (b), only X → Y is correct. In (c), the two records are independent, so neither arrow should appear. A fit failure or any unresolved link keeps the case in the denominator and out of the numerator. For example, with constant dating uncertainty in (a), PCMCI+ detects X → Y in 30/30 cases and recovers the exact graph in 8/30. Accurate dates give one case per run. The last row combines the A/A and B/B window placements. The comparison uses 3 independent runs of each system and 10 chronology draws per run and X/Y shape pair. Each perturbed record has a 20-year RMS age-error target.

## 08_experiment_workflow

Changing the dates repeatedly tests how often each method recovers the known relationship. Each of the 3 runs generates X and Y anew. Within a run number, the systems share the same background fluctuations. A draw assigns a full set of dates to each record by adding one smooth error curve directly to its true ages. X and Y use independent curves with a target root-mean-square error of 20 years per record. X draw 1 is paired with Y draw 1, and so on through draw 10. The same dates are reused across systems for a given run and shape pair. C, L, E and J denote constant, linear, exponential and localized shapes of uncertainty. A and B place the localized intervals at different ages. Figure 07 pools JA/JA and JB/JB. A case counts as exact recovery only if both directions match the known system and the method reports neither an unresolved link nor a failed fit.

## 09_how_three_simulation_runs_are_generated

Each simulation run draws new background fluctuations for the same linear system. Each column follows one run over the same 15.5–14.5 kyr BP interval on its true chronology. The upper row shows the random amount added to X and to Y at each 20-year step. These independent Gaussian innovations have mean zero and fixed standard deviations of 0.888 for X and 0.710 for Y. The seeds for the columns, from left to right, are 20261009, 20261301, 20261302. Each plotted innovation is recovered from the saved record by subtracting its known memory and forcing terms. The lower row shows the resulting X and Y values. Within each column, this one pair of simulated records supplies the values for all 10 chronology draws per shape pair. Figure 10 follows those date draws in the first run.

## 10_how_ten_chronology_draws_are_generated

Each chronology draw gives the same simulated X and Y values a new pair of age scales. The example uses run 1 of the linear X → Y system and the L/L shape pair. In (a), the linear shape sets the standard deviation of proposed age shifts at each age. For each record, draw a smooth Gaussian curve with unit standard deviation and multiply by the local standard deviation in (a). Panel (b) shows the resulting shifts for one paired draw. Add each shift directly to the true age. Positive shifts assign older ages. Keep each whole chronology that preserves sample order and covers 29–1 kyr BP. The dotted lines in (a) and (b) mark the sample examined in (c). In draw 1, a sample truly 20,000 years old is assigned 20,018 yr BP in X and 19,979 yr BP in Y. In (c), each row pairs the same numbered accepted X and Y draws. Each complete row supplies one full pair of time series for causal analysis. All 10 requested pairs are shown.
