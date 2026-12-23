# A Hubble-Scale Test of Dark Matter
**Version 1.2.5 — 23 December 2026**

Version DOI: https://doi.org/10.5281/zenodo.25554399 | [All versions](https://doi.org/10.5281/zenodo.25549235) | [Prior v1.2.4](https://doi.org/10.5281/zenodo.25549236)
[Repository](https://github.com/Jaybell31/hubble-scale-dark-matter) | [Research landing page](https://jaybell31.github.io/hubble-scale-dark-matter/) | [ORCID](https://orcid.org/0009-0009-3321-6530)
Manuscript CC BY 4.0; author-written verification code MIT. Third-party images and datasets retain their original terms (see IMAGE_CREDITS.md).

Version 1.2.0 tightens three analytical bounds, adds zero-safe background and calibration identities, and separates apparent-horizon scale hypotheses from a dynamical cosmology. The archived fit inputs, figures and scores are unchanged. Version 1.2.1 adds two visual illustrations and no revised mathematical bounds or fit scores. Version 1.2.2 expands the visual diagnostics and adds a standalone spherical radial simulator. Version 1.2.3 replaces the UGC11455 drawing with its authentic Pan-STARRS sky cutout and adds five explicit prospective open problems. Version 1.2.4 is a correspondence-metadata-only update; all scientific statements, figures, archived inputs, numerical scores and verifier code remain unchanged. Earlier versions remain immutable.

This distribution contains an editable LaTeX manuscript, rendered PDF, five derived figure PDFs required to compile the source, a compact scientific specification, numerical/falsifier ledger, and a standalone Python 3 verifier. It is a weak-field effective-response test, not a claim that dark matter has been identified or that a theory of quantum gravity or dark energy is complete.

## Contents
- `dark_matter_v1.tex`, `Abelli_2026_Hubble_Scale_Test_Dark_Matter_v1_2_5.pdf`: manuscript and editable source; compile with ordinary LaTeX (two passes) alongside the supplied figure PDFs.
- `core_equations.md`: definitions, equations, assumptions, and scope.
- `verified_numbers.md`: independently checked algebraic/fixed-input bounds and archive-derived numerical diagnostic reaggregations, clearly separated.
- `verify_dm.py`: Python 3 standard library only, no network, datasets, or installation required.
- verify_response.py: exact standard-library scalar-mixture, cascade and lag controls.
- verify_diagnostics.py: standard-library numerical recomputation of the twelve four-bin redshift scores (not an exact interval certificate).
- verify_ordering.py: optional mpmath 1.3.0 interval test (pure-Python backend), retained simpler cross-check.
- verify_compact.py: stdlib outward Decimal/rational 512/896-bit compact-ball bounds, uniform radii 1/3 and 3/4 and negative 4/5 counterexample.
- verify_projected.py: mpmath 1.3.0 outward 512/896 radial projection check with exact series/tails and centered remainder; proves S″<−6.80 for the specified split ball. Both supplements take longer than the lightweight CLI and run without network.
- BEFORE_AFTER_AUDIT.md: line-by-line tightening and limitations ledger.
- REFEREE_AND_FALSIFIERS.md: adversarial conditions and proposed experimental failure tests.
- `redshift_diagnostic.json`: four publicly tabulated summary values and independently recomputed descriptive scores (not a survey-level fit).
- `ADDENDUM_AND_RELEASE.md`: release boundaries, proposed follow-ons and scrub checklist.
- `VERIFICATION_REPORT.md`: concise scoped replay results and release checks.
- `SHA256SUMS`: hashes of this distribution's files (integrity, not a timestamp authority or scientific certification).

## Minimal verifier

```sh
python3 verify_dm.py --verify
python3 verify_dm.py --mass-msun 1e11 --velocity-km-s 200 --length-kpc 1.210094714733 --tol-frac 0.05
```

The second line is a **synthetic demonstration**, not an observed galaxy. Substitute independent measured baryonic mass, attained asymptotic speed and filter length, explicitly choose the fractional tolerance, and optionally provide `--a0-ms2` (independently prescribed acceleration) and `--r-min-kpc` (sampling assessment). JSON displays predictions and residuals; exact Fraction endpoint strings govern the verdict. Exit 0 = within tolerance or successful self-test; 1 = outside tolerance; 2 = invalid input; 3 = indeterminate when rigorous prediction intervals cannot decide the exact boundary. The tolerance is not a confidence level, and a passed arithmetic relation cannot prove microscopic origin, statistical preference, or stability.

The self-test also replays the earlier exact constant proof, tests the sharp flux and contact identities, and checks the monotone compact penalty and conditional horizon conservation. Run the separate dual-precision supplements for the tightened integral bounds. The manuscript's mathematical hypotheses remain necessary. This is not a full survey-refit or full observation-to-figure pipeline.

## Data and release

Primary public inputs: [SPARC](https://astroweb.case.edu/SPARC/) (Lelli et al., doi:10.3847/0004-6256/152/6/157), [KiDS-1000 lensing RAR](https://doi.org/10.1051/0004-6361/202040108), [MUSE-DARK III](https://doi.org/10.1051/0004-6361/202659230) (four-bin summaries available in [Logue, Table 2](https://academic.oup.com/mnras/article/554/1/stag2202/9080946)). No raw private research data or execution history is redistributed. The five-galaxy plot-value table contains only the public SPARC observation/photometry values actually plotted and derived archived predictions, with original SPARC attribution. The stellar maps use tabulated photometry; the H I radius is an extent indicator, never an inferred gas density. The current five-galaxy diagnostic includes five credited third-party telescope cutouts; their source-specific terms are recorded in IMAGE_CREDITS.md. The earlier derived stellar-map gallery remains supplementary. The historical saved fit outputs were checked by reaggregation; the new zero-length numerical control is a separate conditional refit of the same rows. The derived plots are original author graphics using cited public SPARC data released for scientific publication; third-party data retain their original terms. Author approval and release licensing are recorded in ADDENDUM_AND_RELEASE.md.

Batch use: python3 verify_dm.py --input measurements.csv. Required CSV headers: mass_msun,velocity_km_s,length_kpc,tol_frac; optional id,a0_ms2,r_min_kpc. Decimal inputs are parsed exactly; optional blank values are unassessed. The independent-acceleration ratios obey X=Y√Z and are not independent statistical tests.

Supplemental verification: python3 verify_response.py --verify; python3 verify_diagnostics.py --verify; python3 verify_compact.py --verify; install mpmath==1.3.0 if needed, then python3 verify_ordering.py --verify and python3 verify_projected.py --verify. The latter numerical proofs apply to the specified model and spherical geometry, not a full galaxy solution.


## Visual supplement (v1.2.1)
- `galaxy_gallery.pdf`, `plot_galaxy_gallery.py`, `galaxy_gallery_plot_values.csv`, `galaxy_gallery_metrics.json`: reproducible illustration of the five named saved fits. Both saved chi-square sums were reaggregated on exactly the same row masks; no refit or new observations. The NGC3198 example favors NFW; the full-153 adverse comparison remains. Source figures use [SPARC public data](https://astroweb.case.edu/SPARC/) (Lelli, McGaugh & Schombert 2016, DOI 10.3847/0004-6256/152/6/157). The plotting table is credited to the source for observed quantities; no asserted relicense of underlying observations.
- `core_ordering.pdf`, `plot_core_ordering.py`: numerical radial Green-function visualization of the same b=1/3 ball and the same projected units used in Section 3.2. It is not a separate interval certificate; the original six verifiers remain unchanged.
- Plotting dependencies: Python 3, NumPy, SciPy (core figure), Matplotlib. Recreate with `python3 plot_galaxy_gallery.py --verify` and `python3 plot_core_ordering.py --output core_ordering.pdf`. No network or fit optimizer required. The parameter checker remains standard-library-only; optional proof supplements as above.

## Five successes/stress/failure diagnostics (v1.2.3)
- `galaxies_good_vs_bad.pdf`: IC2574 and NGC3893 (lower profiled data residual), UGC11455 (length ambiguity), NGC7814 (central excess) and NGC5055 (declining outer mismatch). These are deliberately selected illustrations, not an independent sample or new fit. Nuisance parameters were profiled in both models; fixed-nuisance and prior-penalty scores are supplied separately. No environment or alternative-order cause is inferred from residuals.
- `good_bad_plot_values.csv`, `good_bad_metrics.json`, `good_bad_ugc11455_lambda_scan.csv`: small attributed derived table (126 rotation rows, including masks; 242 length scan values) and exact saved score sums. UGC11455 scan curves are plotted relative to their respective minima; alternate velocities were not archived and are not fabricated. The nominal-distance radius is a scale marker, not a measured core.
- `galaxy_images/` and `galaxy_image_provenance.json`: four real Legacy Surveys DR10 g/r/z cutouts, **Legacy Surveys / D. Lang (Perimeter Institute)**, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), [survey acknowledgment](https://www.legacysurvey.org/acknowledgment/); figure overlays added. Coordinates from SIMBAD, nominal distance from SPARC. UGC11455 now uses a real Pan-STARRS1 DR1 i/r/g cutout from MAST/STScI via CDS hips2fits; the CDS HiPS database is available under ODbL 1.0 and PS1 source reuse terms apply. See IMAGE_CREDITS.md for the distinct attributions and license notice. All five are telescope images. No raw private data or unmeasured gas densities. Rebuild/check: `python3 plot_good_bad_gallery.py --verify` (NumPy + Matplotlib).
- The earlier v1.2.1 gallery and source remain included as supplemental files. The full-153 comparison and original historical figures are unchanged.

## Optional standalone spherical simulator
Python 3 standard library only; no NumPy, SciPy, network or input data file needed.
```sh
python3 simulate_profile.py --verify
python3 simulate_profile.py --mass-msun 1e11 --plummer-kpc 2.5 --z 0 --omega-m .307 --format json --refine
python3 simulate_profile.py --mass-msun 1e11 --plummer-kpc 2.5 --z 1 --radii-kpc 0,0.5,2.5,10 --output curve.csv
```
Default CSV includes r_kpc, v_baryon_kms, v_unfiltered_kms, v_post_kms, v_split_kms; a0, lambda, V_inf, H0 and settings are emitted to stderr. JSON includes both metadata and rows. Default 40 radii from 0.01 to 100 Plummer radii; use --radii-kpc for a shorter test. The --refine run can take longer because the split stage is a nested radial convolution. The numerical output is binary64, not a rigorous interval proof at arbitrary inputs; the refinement comparison is a diagnostic, not an enclosure. It assumes isolated spherical Plummer baryons and flat matter--Lambda H(z), H0=67.4 by default. All curves retain the original Newtonian baryon force. --smoothing-scale 0 is a no-filter control; values other than 1 are sensitivity diagnostics, not the locked model. A supplied example JSON reproduces selected radii.

## v1.2.3 open challenges
- [OPEN_PROBLEMS.md](OPEN_PROBLEMS.md) and manuscript Sec. 10.4 list five precise, unproved research challenges grounded in the baseline data: central-excess and split-order test, external-field/outer taper and lensing, resolution/nuisance identification, finite material equilibria/stability, and covariant/early-radiation closure. Every proposed repair has a failure criterion. No new fit or completed theory is asserted.
- [IMAGE_CREDITS.md](IMAGE_CREDITS.md) distinguishes four CC BY Legacy Survey images and the fifth PS1/CDS image. Do not apply the author's manuscript license to third-party images or data. Original cutout queries and hashes remain in the image-provenance JSON.

Correspondence: jasonabelli@hotmail.com | LinkedIn: https://www.linkedin.com/in/jason-abelli-98a8742/

## Version 1.2.5: matched zero-length control

Prior archived public version: https://doi.org/10.5281/zenodo.25549236 ; concept DOI for versions: https://doi.org/10.5281/zenodo.25549235 . Repository: https://github.com/Jaybell31/hubble-scale-dark-matter ; landing page: https://jaybell31.github.io/hubble-scale-dark-matter/ . Version 1.2.5 DOI: https://doi.org/10.5281/zenodo.25554399. Author ORCID: https://orcid.org/0009-0009-3321-6530 .

The manuscript retains adverse NFW results and compares the exact analytical zero-length operator evaluated numerically against the original 3D geometry and masks. New fitted numerical outputs are conditional on the original likelihood and three nuisance pulls. The matched 153-galaxy table, descriptive quartiles, gross-versus-net concentration and catalog splits are included in `sparc_lambda0_paired_153.csv` and `sparc_lambda0_paired_summary.json`. The sign is **zero minus post** (positive favors finite length). `sparc_lambda0_numerical_checks.json` contains five numerical refinement results and spherical checks. Run `python3 verify_sparc_lambda0.py --verify` (stdlib only). This reproduces saved aggregation, not the 3D fitting pipeline or a uniform numerical-error certificate. The full historical source archive and new fit outputs remain separately archived with exact checksums; their verification scope is not enlarged here. Public input citation applies to SPARC-derived catalog fields; no asserted relicense of the underlying survey.

For a brief tier-specific numerical check, use `python3 verify_compact.py --verify --bits 512` or `python3 verify_projected.py --verify --bits 512`. Both scripts also accept `--bits 896`; omitting the option runs both precision tiers. The tier selection changes only the executed tier, not the proof logic. `verify_ordering.py --verify` has no tier-selection option. Five refitted numerical controls are also tabulated in `sparc_lambda0_spot_checks.csv`.

**Observed full cold-replay runtime:** All original six verifiers plus the new paired verifier exited 0 on one local core. Measured launch-to-next-launch intervals from sequential log creation timestamps: compact 257.93 s (both 512/896), ordering 7.63 s and projected 37.95 s (both 512/896); the lightweight main, response, redshift and paired aggregators each under 0.1 s during this run. These are observed elapsed intervals, include launch overhead and some PDF work on the same CPU, and are not guaranteed on other systems. Exact receipt and script/log hashes are in `COLD_REPLAY_RECEIPT.json`. The code and proof logic are unchanged from v1.2.4 for all six original verifiers.
