# Open mathematical and experimental challenges

These are prospective, falsifiable extensions. The standalone baseline remains the isolated fixed-coefficient post-filter tested in the manuscript. None of the ideas below has been fitted, demonstrated to repair a failure, or supplied by a completed microscopic or covariant theory. The adverse full-SPARC and KiDS comparisons are unchanged. For replication, use [verify_dm.py](verify_dm.py), [simulate_profile.py](simulate_profile.py), [the archived figure rows](good_bad_plot_values.csv), [case metrics](good_bad_metrics.json) and [the saved length scans](good_bad_ugc11455_lambda_scan.csv). The simulator is spherical and numerical, not a disk solver.

## 1. Central-excess stress test: native three-dimensional filter ordering

**Anchor.** NGC 7814 at 0.63 kpc: observed 265 ± 15 km/s; saved nominal fixed filter 290.72 km/s; profiled filter 314.16 km/s; profiled NFW 276.57 km/s. At 19.53 kpc: observed 214 ± 4.87 km/s, fixed filter 191.77 km/s, profiled filter 206.60 km/s. This is a demonstrable inner/outer tension, not a proof that one nuisance change caused it.

**Test.** With measured baryon density rho_b and a shared boundary geometry, solve Delta Phi_b=4 pi G rho_b, g_N=-grad Phi_b. Let R=(1-lambda² Delta)^(-1) and N[g]=-div f(g)/(4 pi G), where f(g)=g/expm1(sqrt(|g|/a0)), f(0)=0. Compare rho_M=R² N[g_N] with rho_M=R N[R g_N]; solve Delta Phi_M=4 pi G rho_M and retain the untouched Newtonian baryon force. Evaluate the vector-valued smoothing and weak divergence across field zeros in an axisymmetric model. Use independent stellar-population/spectroscopic constraints on radial mass-to-light ratios and the same distance, inclination, PSF and covariance budget for each comparator. Use the numerical Plummer baseline to test the spherical limit before any disk fit.

**Falsifier.** If the preregistered split-order + independently measured baryon model fails the central and outer velocities at their joint uncertainties, that proposed repair fails on the tested galaxies. Do not introduce a free halo amplitude or treat the compact-ball peak theorem as a prediction of the disk residual.

## 2. Outer taper, external-field boundary value problem and lensing

**Anchor.** NGC 5055 peaks at 206 km/s in the saved included rows and ends at 172 ± 4.84 km/s at 54.59 kpc. The profiled isolated filter predicts 180.97 km/s there. The KiDS saved higher-acceleration isolated/softened sensitivity scores are 164.68/127.15 for the same 60 ESD entries. They do not measure an environmental field or taper length.

**Test.** In a local patch with a specified external Newtonian acceleration g_ext, use the exact matched subtraction delta f=f(g_ext+g_N)-f(g_ext), and rho_eq=-div(delta f)/(4 pi G). With R and the source ordering explicitly fixed, solve the anisotropic three-dimensional boundary problem and report the total internal force plus the tracked background. The equality scale r_ext=sqrt(G M_b/|g_ext|) is a guide, not the actual taper. Obtain g_ext from an independent environment analysis and test tilted-ring H I geometry, distance and disk inclination before attributing a declining curve to a physical taper. For the four KiDS mass bins, compute covariance-aware stacked ESD with explicit finite-tail control. A nonrelativistic lensing prediction must state its no-slip assumption; a covariant prediction must derive the appropriate metric potentials.

**Falsifier.** If measured environmental fields, independently constrained geometry and a converged calculation cannot reproduce declining rotation curves and covariance-aware large-radius ESD without extra per-galaxy/per-bin amplitudes, reject this particular external-field repair. The static isolated baseline is not rescued by a numerical coincidence of length scales.

## 3. Resolution and baryonic nuisance identification

**Anchor.** UGC 11455 has two saved fixed-nuisance scan valleys at both acceleration settings; the winners exchange between 0.8201 kpc and 0.0008330 kpc. Its nominal lambda_p=1.3665 kpc and first retained R_min=0.62 kpc actually satisfy the nominal R_min<=lambda_p/2 filter, but the tiny fitted length is far below the data resolution. IC 2574 filter data chi-square per included row changes from 119.6485 fixed to 1.9216 profiled (NFW 30.4922 profiled), with different saved penalties. This does not identify which nuisance parameter, or which physical mechanism, is responsible.

**Test.** Preregister independently determined distances, velocity-field inclination and stellar mass-to-light priors. Obtain PSF/beam-aware CO, optical IFU and H I kinematics reaching R<lambda_p/3 where feasible; distinguish the finite smoothing limit from exact zero smoothing by convolving predictions through the measured instrument response, not by calling small fitted parameters resolved. For gas-rich dwarfs, use independent TRGB distances where available and test noncircular velocity harmonics, inclination and gas scale height. Refit and score both anchors with matched data, priors and held-out validation.

**Falsifier.** If independently resolved, isolated systems exhibit a systematic coefficient displacement outside independently budgeted observational uncertainties, the universal fixed-alpha prediction fails in that tested regime. If the competing wells persist despite a validated resolution and nuisance budget, a unique core-scale interpretation fails.

## 4. Finite tapered material equilibria and continuum stability

**Anchor.** The untapered logarithmic potential and stated finite-anisotropy-radius material-halo classes face the obstructions in Sections 3–5. The hypothetical tapered equilibrium is distinct.

**Test.** Supply a positive finite-mass density and a self-consistent potential, exhibit an admissible nonnegative phase-space distribution f(E,L), and verify its density and boundary matching. For Hamiltonian H0, linearize the collisionless system: partial_t delta f+{delta f,H0}+{f0,delta Phi}=0, coupled to the stated response for delta Phi. A growing normal mode exp(-i omega t) has Im omega>0. Construct the infinite-dimensional action-angle response with explicitly controlled higher modes, tails, continuum resonances and convergence of any finite response determinant (e.g. Fouvry–Prunet methods where the hypotheses apply). Do not infer continuum stability from a finite truncation.

**Falsifier.** Failure of nonnegative phase-space realization, or a certified growing mode on an admitted equilibrium, rejects that material-halo realization. It does not by itself settle the separate effective-force prescription.

## 5. Covariant response and early-universe viability

**Anchor.** A static spatial multiplier cannot identify the dynamic stage count or clock kernel; the stated constant-positive-fraction vacuum sharing with separately conserved radiation forces rho_c ~ -4 f rho_r/(1+3 f)<0 as scale factor A tends to zero. Those are obstructions within their respective hypotheses.

**Test.** Formulate a covariant action or a well-posed two-time response on a dynamical timelike rest-frame field, with the full conservation and constraint system. Require the static flat-slice limit (1+lambda² k²)^(-2) and derive, rather than insert, metric slip and causal response. With time-dependent vacuum fraction or a different exchange law explicitly declared, prove nonnegative species densities, verify expansion against BBN/BAO/supernova data and evolve the coupled photon/baryon/matter/neutrino perturbations to predict CMB acoustic peaks, polarization and lensing. Test gravitational-wave propagation and Solar-system constraints separately.

**Falsifier.** If the hypothesized completion cannot satisfy positive energy and stability, or contradicts prospectively specified joint cosmological and local tests, reject that completion. A galactic Hubble-scale match alone does not establish the action, expansion or CMB.

Correspondence: jasonabelli@hotmail.com | LinkedIn: https://www.linkedin.com/in/jason-abelli-98a8742/
