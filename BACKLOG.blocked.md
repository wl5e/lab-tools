# Blocked items

Moved here after three failed attempts. Fix the item (or split it) and move it
back to BACKLOG.md to retry.
- `qpcr-efficiency-formula` Apply the efficiency-corrected fold-change formula. Acceptance: fold change uses `(1+E)^-ddCq` and equals the current result when every E is 1.0; tested numerically. Demo: `lab-tools qpcr --input qpcr.csv --efficiencies efficiencies.csv`. Files: lab_tools/molecular/qpcr.py, tests/test_qpcr.py
  blocked: 3 attempts failed (2026-10-26)
- `qpcr-efficiency-output` Expose the corrected fold change in the Result and CSV output. Acceptance: the output gains an `efficiency_corrected` column without breaking existing columns; a test asserts the schema. Demo: `lab-tools qpcr --input qpcr.csv --efficiencies efficiencies.csv --format csv`. Files: lab_tools/molecular/qpcr.py, tests/test_qpcr.py
  blocked: 3 attempts failed (2026-10-26)
- `qpcr-grubbs-output` Report flagged/excluded replicates in the qPCR output. Acceptance: the output lists flagged Cq values and the means are recomputed when `--outliers grubbs` is used; tested. Demo: `lab-tools qpcr --input qpcr.csv --outliers grubbs`. Files: lab_tools/molecular/qpcr.py, tests/test_qpcr.py
  blocked: 3 attempts failed (2026-10-27)
- `elisa-4pl-ci` Compute delta-method confidence intervals for 4PL unknowns. Acceptance: `concentration_ci` returns finite bounds for a known curve instead of NaN; tested against a synthetic curve. Demo: `lab-tools elisa unknowns --input samples.csv --ci 95`. Files: lab_tools/analytical/elisa.py, tests/test_elisa.py
  blocked: 3 attempts failed (2026-10-28)
- `elisa-4pl-output` Attach the 4PL confidence interval to unknown-sample output. Acceptance: the text and CSV outputs include lower/upper concentration bounds; a test asserts both. Demo: `lab-tools elisa unknowns --input samples.csv --ci 95 --format csv`. Files: lab_tools/analytical/elisa.py, tests/test_elisa.py
  blocked: 3 attempts failed (2026-10-28)
- `hplc-per-injection-n` Average plate count across replicate injections. Acceptance: per-injection N is computed and the reported N is the mean, not replicate 0; tested on a 3-injection fixture. Demo: `lab-tools hplc-sst --input peaks.csv --injection-col injection`. Files: lab_tools/analytical/hplc_sst.py, tests/test_hplc_sst.py
  blocked: 3 attempts failed (2026-10-28)
- `hplc-sst-signal-to-noise` Add a signal-to-noise column to HPLC SST. Acceptance: a noise input or blank-injection column yields S/N per peak; tested with a known ratio. Demo: `lab-tools hplc-sst --input peaks.csv --noise-col noise`. Files: lab_tools/analytical/hplc_sst.py, tests/test_hplc_sst.py
  blocked: 3 attempts failed (2026-10-30)
- `cfu-ci-output` Report the CFU confidence interval in text and JSON. Acceptance: both outputs include lower/upper CFU/mL; tested. Demo: `lab-tools cfu calculate --counts 30 --dilution 1e-2 --volume 1 --ci`. Files: lab_tools/microbiology/cfu.py, tests/test_cfu.py
  blocked: 3 attempts failed (2026-11-02)
- `cfu-tntc-extrapolation` Add a conservative TNTC lower-bound mode. Acceptance: all-TNTC plates return a documented lower bound instead of an error, and a test covers it. Demo: `lab-tools cfu calculate --counts TNTC --dilution 1e-2 --volume 1 --tntc lower-bound`. Files: lab_tools/microbiology/cfu.py, tests/test_cfu.py
  blocked: 3 attempts failed (2026-11-02)
- `bioburden-cp` Compute process capability Cp against user alert/action limits. Acceptance: `--lsl` and `--usl` produce Cp from the within-subgroup sigma; tested numerically. Demo: `lab-tools bioburden-spc --input data.csv --lsl 0 --usl 100 --capability`. Files: lab_tools/microbiology/bioburden_spc/chart.py, tests/test_bioburden_spc.py
  blocked: 3 attempts failed (2026-11-02)
- `bioburden-cpk` Compute Cpk and report the limiting side. Acceptance: Cpk equals min(CPU, CPL) and the report names the limiting side; tested. Demo: `lab-tools bioburden-spc --input data.csv --lsl 0 --usl 100 --capability`. Files: lab_tools/microbiology/bioburden_spc/chart.py, tests/test_bioburden_spc.py
  blocked: 3 attempts failed (2026-11-03)
- `bioburden-alert-action-limits` Surface alert/action limits on the SPC chart. Acceptance: limits are accepted from CLI or CSV, drawn/labelled, and tested. Demo: `lab-tools bioburden-spc --input data.csv --alert 50 --action 80`. Files: lab_tools/microbiology/bioburden_spc/chart.py, tests/test_bioburden_spc.py
  blocked: 3 attempts failed (2026-11-03)
- `growth-aic` Add SSR and AIC to the growth-curve fit result. Acceptance: AIC is computed from SSR and parameter count, and a test checks a known fit. Demo: `lab-tools growth-curve fit --input od.csv`. Files: lab_tools/microbiology/growth_curve/analyzer.py, tests/test_growth_curve_analyzer.py
  blocked: 3 attempts failed (2026-11-03)
- `growth-bic` Add BIC and per-well model selection. Acceptance: BIC is reported and the selected model is the lower criterion; tested on synthetic logistic/Gompertz data. Demo: `lab-tools growth-curve fit --input od.csv --select bic`. Files: lab_tools/microbiology/growth_curve/analyzer.py, lab_tools/microbiology/growth_curve/main.py, tests/test_growth_curve_analyzer.py
  blocked: 3 attempts failed (2026-11-04)
- `growth-blank-subtraction` Subtract a blank well before fitting. Acceptance: `--blank` subtracts the per-timepoint blank and clamps negatives to zero; tested. Demo: `lab-tools growth-curve fit --input od.csv --blank BLANK`. Files: lab_tools/microbiology/growth_curve/analyzer.py, lab_tools/microbiology/growth_curve/main.py, tests/test_growth_curve_analyzer.py
  blocked: 3 attempts failed (2026-11-04)
- `phylogeny-jc69` Add the Jukes-Cantor distance correction. Acceptance: the corrected distance matches the JC69 formula and rejects p >= 0.75 with a clear error; tested. Demo: `lab-tools phylogeny nj --input distances.phy --distance-model jc69`. Files: lab_tools/molecular/phylogeny.py, tests/test_phylogeny.py
  blocked: 3 attempts failed (2026-11-04)
- `phylogeny-bootstrap` Add bootstrap support values to neighbor-joining. Acceptance: `--bootstrap 100` annotates the Newick tree with support and is deterministic under a fixed seed; tested. Demo: `lab-tools phylogeny nj --input distances.phy --bootstrap 100 --seed 42`. Files: lab_tools/molecular/phylogeny.py, tests/test_phylogeny.py
  blocked: 3 attempts failed (2026-11-06)
- `sterility-membrane-sizing` Add membrane-filtration unit sizing per USP <71>. Acceptance: the membrane mode returns the documented minimum units for a given fill volume and is tested against the compendial table. Demo: `lab-tools sterility size --method membrane --fill-volume 100`. Files: lab_tools/sterility/sterility.py, tests/test_sterility.py
  blocked: 3 attempts failed (2026-11-06)
- `sterility-membrane-cli` Expose `--method {direct,membrane}` on the sterility CLI. Acceptance: both methods run, the default stays direct, and a subprocess test covers the flag. Demo: `lab-tools sterility size --method membrane --fill-volume 100`. Files: lab_tools/sterility/sterility.py, tests/test_sterility.py
  blocked: 3 attempts failed (2026-11-06)
- `endotoxin-eu-unit` Report the limit in EU/unit alongside EU/mg and EU/mL. Acceptance: the output includes the unit-correct limit and does not change mass-based results; tested. Demo: `lab-tools endotoxin limit --dose 100 --dose-unit IU --potency 10`. Files: lab_tools/sterility/endotoxin/core.py, lab_tools/sterility/endotoxin/cli.py, tests/test_endotoxin.py
  blocked: 3 attempts failed (2026-11-11)
- `endotoxin-device-limits` Add USP <161> device endotoxin limits. Acceptance: a device mode uses the device limit and extraction volume and is tested. Demo: `lab-tools endotoxin limit --device --extraction-volume 10`. Files: lab_tools/sterility/endotoxin/core.py, lab_tools/sterility/endotoxin/cli.py, tests/test_endotoxin.py
  blocked: 3 attempts failed (2026-11-11)
- `pipette-evap-io` Accept an optional evaporation-loss column in pipette calibration input. Acceptance: the column is optional, parsed as mg, and a test covers present/absent. Demo: `lab-tools pipette-cal --input pipette.csv --evaporation-col Evap_mg`. Files: lab_tools/lab_ops/pipette_cal/io.py, tests/test_pipette_cal_io.py
  blocked: 3 attempts failed (2026-11-11)
- `pipette-uncertainty-repeatability` Add repeatability and accuracy uncertainty components. Acceptance: the components are computed from the replicates and reported; tested against a hand calculation. Demo: `lab-tools pipette-cal --input pipette.csv --uncertainty`. Files: lab_tools/lab_ops/pipette_cal/core.py, tests/test_pipette_cal_core.py
  blocked: 3 attempts failed (2026-11-13)
- `lod-loq-snr` Add the signal-to-noise LOD/LOQ method. Acceptance: blank noise yields LOD=3.3*S/N and LOQ=10*S/N, tested with a known noise level. Demo: `lab-tools lod-loq --input calibration.csv --method snr --noise 2.5`. Files: lab_tools/analytical/lod_loq.py, tests/test_lod_loq.py
  blocked: 3 attempts failed (2026-11-16)
- `lod-loq-snr-cli` Expose `--method {residual,snr}` and `--noise`. Acceptance: the default remains residual, SNR mode runs, and a subprocess test covers both. Demo: `lab-tools lod-loq --input calibration.csv --method snr --noise 2.5`. Files: lab_tools/analytical/lod_loq.py, tests/test_lod_loq.py
  blocked: 3 attempts failed (2026-11-16)
- `mpn-json` Add JSON output to MPN. Acceptance: `--json` emits estimate, CI and warnings as valid JSON; tested. Demo: `lab-tools mpn --input mpn.csv --json`. Files: lab_tools/microbiology/mpn.py, tests/test_mpn.py
  blocked: 3 attempts failed (2026-11-18)
- `sterility-json` Add JSON output to sterility sizing. Acceptance: `--json` emits units and volumes as valid JSON; tested. Demo: `lab-tools sterility size --method membrane --fill-volume 100 --json`. Files: lab_tools/sterility/sterility.py, tests/test_sterility.py
  blocked: 3 attempts failed (2026-11-18)
- `restriction-json` Add JSON output to restriction digests. Acceptance: `--json` emits cut sites and fragment sizes as valid JSON; tested. Demo: `lab-tools restriction digest --seq ACGTACGT --enzyme EcoRI --json`. Files: lab_tools/molecular/restriction/cli.py, tests/test_restriction.py
  blocked: 3 attempts failed (2026-11-20)
- `hplc-json` Add JSON output to HPLC SST. Acceptance: `--json` emits plates, tailing, resolution and %RSD as valid JSON; tested. Demo: `lab-tools hplc-sst --input peaks.csv --json`. Files: lab_tools/analytical/hplc_sst.py, tests/test_hplc_sst.py
  blocked: 3 attempts failed (2026-11-25)
- `lod-loq-json` Add JSON output to LOD/LOQ. Acceptance: `--json` emits slope, Sy, LOD and LOQ as valid JSON; tested. Demo: `lab-tools lod-loq --input calibration.csv --json`. Files: lab_tools/analytical/lod_loq.py, tests/test_lod_loq.py
  blocked: 3 attempts failed (2026-11-25)
- `growth-curve-json` Add JSON output to growth-curve fitting. Acceptance: `--json` emits per-well parameters and model choice as valid JSON; tested. Demo: `lab-tools growth-curve fit --input od.csv --json`. Files: lab_tools/microbiology/growth_curve/main.py, tests/test_growth_curve_analyzer.py
  blocked: 3 attempts failed (2026-11-25)
- `common-error-format` Use one error format across the CLI. Acceptance: malformed input prints `error: <tool>: <message>` and exit 2; tested for three tools. Demo: `lab-tools cfu calculate --counts nope`. Files: lab_tools/cli.py, tests/test_cli.py
  blocked: 3 attempts failed (2026-11-26)
- `cli-list-tools` Add `lab-tools list` with tool names and one-line descriptions. Acceptance: the command exits 0 and prints all 17 tools; tested. Demo: `lab-tools list`. Files: lab_tools/cli.py, tests/test_cli.py
  blocked: 3 attempts failed (2026-12-01)
- `cfu-serial-dilution-planner` Add a serial-dilution planner to cfu. Acceptance: it returns tube volumes and dilution factors for a target concentration; tested. Demo: `lab-tools cfu plan --stock 1e8 --target 1e3 --volume 1`. Files: lab_tools/microbiology/cfu.py, tests/test_cfu.py
  blocked: 3 attempts failed (2026-12-01)
- `mpn-unequal-replicates` Support unequal replicate volumes in MPN. Acceptance: the likelihood uses per-tube volumes and a test compares equal vs unequal designs. Demo: `lab-tools mpn --input mpn_unequal.csv`. Files: lab_tools/microbiology/mpn.py, tests/test_mpn.py
  blocked: 3 attempts failed (2026-12-01)
- `elisa-5pl` Add a 5-parameter logistic model to ELISA fitting. Acceptance: 5PL fits a known asymmetric curve and exposes the fifth parameter; tested. Demo: `lab-tools elisa fit --input standards.csv --model 5pl`. Files: lab_tools/analytical/elisa.py, tests/test_elisa.py
  blocked: 3 attempts failed (2026-12-02)
- `hplc-capacity-selectivity` Add capacity factor and selectivity to HPLC SST. Acceptance: both metrics are computed from retention times and tested. Demo: `lab-tools hplc-sst --input peaks.csv --void-time 1.2`. Files: lab_tools/analytical/hplc_sst.py, tests/test_hplc_sst.py
  blocked: 3 attempts failed (2026-12-02)
- `pipette-as-found-as-left` Add as-found/as-left modes to pipette calibration. Acceptance: the mode changes the pass/fail interpretation and is tested. Demo: `lab-tools pipette-cal --input pipette.csv --mode as-left`. Files: lab_tools/lab_ops/pipette_cal/cli.py, tests/test_pipette_cal_core.py
  blocked: 3 attempts failed (2026-12-03)
- `endotoxin-route-k` Add route-specific K factors to endotoxin limits. Acceptance: parenteral, intrathecal and radiopharmaceutical routes select the correct K; tested. Demo: `lab-tools endotoxin limit --route intrathecal --dose 5`. Files: lab_tools/sterility/endotoxin/core.py, tests/test_endotoxin.py
  blocked: 3 attempts failed (2026-12-03)
- `phylogeny-distance-matrix` Accept aligned FASTA and compute the distance matrix. Acceptance: aligned FASTA yields a matrix and the tree command accepts it; tested. Demo: `lab-tools phylogeny distances --input alignment.fasta`. Files: lab_tools/molecular/phylogeny.py, tests/test_phylogeny.py
  blocked: 3 attempts failed (2026-12-12)
- `cfu-countable-range-profiles` Add configurable countable-range profiles. Acceptance: a profile changes the accepted plate range and is tested. Demo: `lab-tools cfu calculate --counts 300 --dilution 1e-3 --volume 1 --range 30-300`. Files: lab_tools/microbiology/cfu.py, tests/test_cfu.py
  blocked: 3 attempts failed (2026-12-12)
- `sterility-ep-tables` Add EP 2.6.1 table differences to sterility sizing. Acceptance: `--pharmacopoeia EP` selects the EP table and is tested. Demo: `lab-tools sterility size --method membrane --fill-volume 100 --pharmacopoeia EP`. Files: lab_tools/sterility/sterility.py, tests/test_sterility.py
  blocked: 3 attempts failed (2026-12-12)
- `hplc-sst-outlier-injections` Flag outlier injections in HPLC replicate data. Acceptance: a spiked retention time is flagged by a Grubbs-style check; a test exercises the flag and output. Demo: `lab-tools hplc-sst peaks.csv --outliers grubbs`. Files: lab_tools/analytical/hplc_sst.py, tests/test_hplc_sst.py — Replicate injections often contain one bad run that inflates %RSD and resolution.
  blocked: 3 attempts failed (2026-12-18)
