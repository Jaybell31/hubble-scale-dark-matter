# Core equations, conventions and scope

## Static, standalone weak-field hypothesis
Let `G=6.67430e−11 m³ kg⁻¹ s⁻²`, baryonic mass M_b (kg), density ρ_b (kg m⁻³), Newtonian baryon potential Φ_b (m² s⁻²), extra potential Φ_M, positive acceleration a₀ (m s⁻²) and smoothing length λ (m). Spatial coordinates are physical Cartesian coordinates on a flat slice. Δ = ∑∂ᵢ², Fourier angular wavenumber k (m⁻¹) gives Δ→−k². The potential gauge is an arbitrary additive constant, e.g. Φ(r_M)=0 in the isolated confining spherical calculation. Define

- ΔΦ_b = 4πGρ_b; g_N = −∇Φ_b.
- ν−1 = 1/expm1(√(|g_N|/a₀)).
- 4πGρ_eq = −∇·[(ν−1)g_N].
- (1−λ²Δ)²ΔΦ_M = 4πGρ_eq; Φ = Φ_b + Φ_M, g = −∇Φ.
- ρ_f = K_λ * ρ_eq; K_λ(s) = exp(−s/λ)/(8πλ³); K̂_λ(k) = (1+λ²k²)⁻².
- For x=s/λ, F_j(x)=1−exp(−x)∑_{i=0}^{j−1}xⁱ/i!. F₃ is the enclosed fraction of the normalized point kernel; F₄=F₃−xF₃′/3 is the distinct tidal coefficient. The source need not be globally nonnegative in nonspherical geometries; the filter is not a particle ontology.

The source construction follows [Milgrom (2010)](https://doi.org/10.1111/j.1365-2966.2009.16184.x); the equal-length sixth-order spatial operator has prior art in [Lazar (2020)](https://doi.org/10.1103/PhysRevD.102.096002). This paper tests the specified combination, not invention of those separate ingredients.

## Isolated asymptote and coefficient
r_M = √(GM_b/a₀), α = λ/r_M, V∞⁴ = GM_b a₀. Consequently λV∞² = α GM_b. The *hypothesized* α=1/(2π√2) ≈0.11254 gives λ=GM_b/(2π√2 V∞²). This exact algebra does not determine α. The circular speed in an axisymmetric potential satisfies V_c²(R)=R∂_RΦ(R,0). A finite-radius velocity is not automatically V∞. The width α=1/6 is a different filter, not a reparametrization that preserves the same fits. Numerical normalization choices are 1.0422453 and 1.3896604 ×10⁻¹⁰ m s⁻² (not independently measured universal values).

Optional background law: a₀(z)=a₀(0)H(z)/H₀, proportional to inverse apparent-horizon radius (R_A=c/H in flat FLRW); the future event radius R_e(A)=A∫_A^∞ c dA′/(A′²H(A′)) is a distinct prescription, where the integral exists. This is not a derived microscopic law. For c=1 and metric signature (−,+,+,+), comoving u²=−1, h_μν=g_μν+u_μu_ν. The rest-space double-projected scalar differential operator gives A⁻² spatial Laplacian on flat FLRW; it does not supply a causal time evolution or unique covariant stress tensor.

## Spherical model and testable restrictions
In dimensionless units G=M_b=r_M=1, a=λ/r_M, b=Plummer radius/r_M, B_b(r)=r³/(r²+b²)^(3/2). Use matched baryon source and force, not force-only softening:
M_b^eq(r)=B_b(r)/expm1(√B_b(r)/r).

Define m(r)=4πρ_f(r), u=r/a, v=s/a.
```
m(r) = ∫₀^∞ [(1+|u−v|)e^(−|u−v|) − (1+u+v)e^(−u−v)]/(4a³uv) dM_b^eq(s)
Φ′(r) = [B_b(r)+∫₀^r m(s)s² ds]/r²
6a⁵ m″(0) = J_b(a) = ∫₀^∞ M_b^eq(ay)e^(−y)(1−2/y−2/y²)dy
```
Use radial limits when u or v=0. The corrected shell fraction at u=v=1 is (9e⁻²−1)/4. A positive curvature and increasing total potential preclude a nonnegative stationary isotropic material halo. At α=1/(2π√2), the compact point-source moment inequality gives λ²Δρ_f(0)>ρ_f(0)/10. For an isolated uniform baryonic ball the complete normalized curvature C_b=λ²Δρ_f(0)/(M_bK_λ(0))>1/650 uniformly for 0<R_b≤λ/3, and >1/60000 uniformly for 0<R_b≤3λ/4, with positive central density. At fixed R_b=4λ/5, C_b<−0.000315, so the positive-curvature scope cannot be extended indiscriminately. This excludes that exact isotropic material realization only.

For untruncated spherical flat rotation m∼r⁻², Φ∼log r; total mass diverges. Use ordinary energy E=Φ+v²/2 (higher toward escape; no finite escape energy). Isotropic m(Φ)=4π√2∫_Φ^∞f(E)√(E−Φ)dE; inverse f(E)=(√8π²)⁻¹∫_E^∞ m″(Φ)/√(Φ−E)dΦ, with stated boundary falloff. Here f is normalized to m, and physical density distribution is f/(4π) in normalized units; primes in inversion are potential derivatives. A nonnegative f forces m nonincreasing with Φ.
For Cuddeford L^(−2β)f(Q) with Q=E+L²/(2r_a²), β<1,
h=r^(2β)(1+r²/r_a²)^(1−β)m=C_β∫_Φ^∞f(Q)(Q−Φ)^(1/2−β)dQ,
C_β=2^(3/2−β)π^(3/2)Γ(1−β)/Γ(3/2−β).
Finite r_a and β≤1/2 contradict nonnegative f in the untruncated flat model because the weighted integral must tend to zero while h tends to a positive constant. A point mass with bounded core requires β≤−1/2; at equality, negative central curvature excludes the marginal constant-anisotropy case. A finite outer taper changes the boundary problem. Positive sampled f or failure of a sufficient energy-ordering criterion is not continuum stability proof.

## Additional conditional physical tests
- No-slip lensing is externally assumed: for spherical M(<r), M_cyl(R)=∫₀^(π/2) cosθ M(<R/cosθ)dθ and ΔΣ=(M_cyl−RM_cyl′/2)/(πR²). Full geometry, selection and covariance matter.
- External surface delivery at donor mass density h, throughput factor f and speed cap c_s: t_supply=M/(4π h f c_s R²). Newtonian cold radial fall from rest in final central mass M with no Λ gives t_ff=πR^(3/2)/√(8GM). Minimizing max of those two clocks gives R=(A_s/B_s)^(2/7), A_s=M/(4πhfc_s), B_s=π/√(8GM). Initial stock, geometry and independent donor data are premises, not predictions.
- Positive field energy and material halo interpretation are distinct. On a flat static slice fixed source, the spatial functional using p=Φ_M, d=Δp and B=(|∇p|²+2λ²d²+λ⁴|∇d|²)/2 is ∫[B/(4πG)+ρ_eq p] d³x. Its compact-support variation gives the sixth-order equation; it is not a covariant evolution.
- Continuity and Poisson constrain a translating decaying longitudinal current j=(∇∇Ψ)v/(4πG). Along n=v/|v|, nᵀH_STF n=4πG(n·j/|v|−δρ_T/3). A projected-current cap alone cannot bound the trace-free tide absent independent density/contrast bounds.

The mathematics above can be stated and tested independently. Derivation of the static coefficient, a conserved covariant stress/evolution and microphysical ontology are separate, open questions. No conclusion in this document assumes they have been solved.

## Static response identifiability and nonlinear ordering (new in v1.1)
For x=(kλ)², normalized positive fixed scalar-resolvent mixtures require A₂≥A₁²; the squared resolvent has (A₁,A₂)=(2,3), impossible. At matched mean the Jensen gap is x²/[(1+2x)(1+x)²]>0. Finite signed measures also fail the pole-order test on the full axis. For positive m-stage mixtures,
A₂−(m+1)A₁²/(2m)=(m+1)Var(S)/(2m)+½E∑(tᵢ−S/m)², S=∑tᵢ.
Two stages saturate only at t₁=t₂=1, but common within-path t~Beta(2,m−2) gives the same static T for every m≥3. Conditional equal independent clocks give normalized lag 1−2x/[m(1+x)]; correlated clocks τ(t)=tτ erase the distinction.

At g=0 extend F(g)=g/expm1(√(|g|/a₀)) by F(0)=0; |F|≤√(a₀|g|) and |F(g₂)−F(g₁)|≤√(2a₀|g₂−g₁|). The matched external background is F(g_ext+δg)−F(g_ext), not F(δg). Hessian tensor [F₃I−3F₄nnᵀ]/(4πs³) has trace Kλ, limit I/(24πλ³); uniform flux leaves F∞/3 only if the exterior boundary term is omitted. Shell numerator is exactly ∫_{|u−v|}^{u+v}t exp(−t)dt≥0; axis kernel limits exp(−v)/(2a³), exp(−u)/(2a³), double-origin limit 1/(2a³).

Let R=(1−λ²Δ)⁻¹, N[g]=−div F[g]/(4πG). Fitted two-post ρ_post=R²N[g_N]; alternative split ρ_split=R N[R g_N], physical baryon force unchanged. Set s=r/λ, ξ=r_M/λ, g=|Rg_N|/(GM_b/λ²), h=g/expm1(ξ√g), P=4πλ³ρ_split/M_b. Then P′=s⁻²∫₀ˢt²Pdt−h. Point split P′(0+) = −1/[2 expm1(2π)], post P″(0)>0.00028679 at ξ=2π√2. Regular split presmoothed core g=c₁s+O(s³) gives P(s)−P(0)=−2√c₁ s^(3/2)/(3ξ)+O(s²).

For specified uniform ball R_b=λ/3 set y=ξ²m/s², h̃=y/expm1√y, with m the presmoothed enclosed mass of the paper. The exact square exp(q)−1≥(5/4)q²+q[(q−9/4)²/6+5/32], q=√y, gives h̃≤4/5, also h̃≤ξ/s. J(x)=2∫₀∞ h̃(√(x²+z²))/√(x²+z²) dz, projected units S=4πGΣ_split/a₀, Psrc=(x²J)'/x. S(0)=∫₀∞x²K₁(x)J(x)dx and S″(0)=(S(0)−Psrc(0))/2. The original Jensen estimate remains a cross-check; exact radial reduction (B=e^{-s}Shi(s)+sinh(s)E1(s), A=B−sB′, S(0)=2∫h̃ A ds) yields 21.27838<Psrc(0)<21.28538, 7.58204<S(0)<7.65403, S″(0)<−6.80 at 512/896 bits. This is the split phantom column only, not shear, full lensing/slip, or a fit.

For independent a₀ the ratios X=λ/(αGM/V²),Y=λ/(α√(GM/a₀)), Z=V⁴/(GM a₀) obey X=Y√Z: not three independent tests.

Point Hessian trace-free part is GM F₄/s³(I−3nnᵀ), not F₃; the acceleration gradient is minus the Hessian. For spherical no-slip mass, ΔΣ=2/R²∫₀ᴿr[Σ(r)−Σ(R)]dr. A constant sheet cancels, and regular Σ=Σ₀+κR²/2+o(R²) gives ΔΣ=−κR²/4+o(R²). With g=GM/r² for enclosed M, g→0 and absolute integrability, Abel deprojection is g(r)=4G∫₀^(π/2)ΔΣ(r/sinθ)dθ. Local g=4GΔΣ is not general; a finite measured radial range requires a validated tail.


## Additional v1.2 identities (scope-limited)
- Sharp zero-safe flux modulus √(2a₀|δg|); f=√a₀ g/√|g|−g/2+E, E aligned g and |E|≤|g|^(3/2)/(12√a₀). At fixed g, |f(a₂,g)−f(a₁,g)|≤√|g| |√a₂−√a₁|.
- Matched density residual with constant background: ||δρ_f||∞≤√(2a₀||δg||∞)/(4πGλ), and the subtraction at evaluation point gives Lipschitz bound (15√π/16)√(2a₀L_g/λ)/(4πG).
- Conditional a₀∝H and fixed M,α: λ/A stays constant in pure radiation, fixed comoving-mode static multiplier need not become unity; λ/R_A∝√H warns against arbitrary early extrapolation. If V=fρ_tot constant fraction 0<f<1, pressureless recipient and conserved radiation, the total continuity equation gives ρ_c∼−4fρ_r/(1+3f) at A→0, excluding that positive-density completion. Pure vacuum stress contracts to zero against null vectors. None is a CMB transfer function, field existence proof, or wormhole prediction.

## Matched three-way observational diagnostic (v1.2.5)
153 galaxies, 3,166 included rows, matched 3D geometry/nuisance profiling. Data chi²: unfiltered 15,536.828 (4.907/row), post-filter 15,113.392 (4.774/row), NFW 11,043.016 (3.488/row). Post-filter improves by 423.436 data and 295.748 penalized relative to unfiltered; NFW remains best in-sample. 98/153 galaxies improve (93 after saved prior penalties). Four-bin free-amplitude H(z)/event horizon/constant χ²: 3.926/9.761/30.140; fixed: 4.063/245.902/538.035. Descriptive diagnostics, not a full cosmological fit. Run `python3 verify_dm.py --verify` and `python3 verify_sparc_lambda0.py --verify`.
