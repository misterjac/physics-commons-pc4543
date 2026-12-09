# A finite-volume constraint on local ETH spectra from a slow density mode

## Observables and hypotheses

Let N=L^d and let n_x be the bounded Hermitian operators of a local conserved density of an isolated lattice Hamiltonian. Set ℏ=1. In a charge sector choose a stationary ensemble diagonal in energy, with probabilities p_i supported on a bulk shell. For a frequency set B define the positive matrix G(B) by its quadratic form

    v* G(B) v = Σ_{i,j} p_i |Σ_x v_x ⟨j|n_x|i⟩|² 1_{E_j−E_i ∈ B, E_j≠E_i}.

The final states range over all states allowed by the local operators, including transitions between different momentum sectors when applicable. Equal-energy blocks are removed in full. An equivalent result holds for two-sided shell restriction provided the same restriction is used for all correlations and static assumptions. Write μ_v(B)=v*G(B)v and ν_x(B)=G_xx(B). Assume G(ℝ)≤χ I with a size-independent χ>0. A sufficient condition is a uniform bound on the absolute row sums of the connected equal-time covariance. Centering the densities preserves the inelastic part and removing any set of transition vectors reduces their Gram matrix in positive order. In a fixed charge sector G(B) annihilates the uniform vector for a density whose sum is the sector charge.

For a normalized mode with |v_x|=1/√N let s=μ_v(ℝ)>0 and C(t)=∫exp(iωt)dμ_v(ω). A nonzero lattice Fourier mode is an example, also in a disordered sample. The dynamical input below is a sustained autocorrelation of this mode in the same shell in which the spectral constraint is used.

## Two time windows

Use the triangular average A(T)=T⁻¹∫_{−T}^T (1−|t|/T) Re C(t) dt. Its multiplier is sinc²(ωT/2), with sinc(u)=sin(u)/u and sinc(0)=1. If A(T)≥s/2 then

    μ_v(0<|ω|≤4/T) ≥ s/3.

Indeed the multiplier lies in [0,1] and is at most 1/4 outside the band. Persistence Re C(t)≥s/2 for all 0≤t≤T suffices since the triangular average is normalized and the real autocorrelation is even. A lone revival at T does not suffice.

If also A(KT)≤s/16 for K>1, the central mass in |ω|≤1/(KT) is at most 36s/529. On that interval the late multiplier is at least (23/24)² by the elementary sine bound at |u|≤1/2. Consequently the annulus 1/(KT)<|ω|≤4/T has mass at least (1/3−36/529)s>s/4. Both tests accept discrete spectra.

## How many sites must see the mode?

Suppose for some B that μ_v(B)≥m>0 and put η=m/χ. For 0≤θ<η let R be the sites with ν_x(B)>θχ/N. Their fraction obeys

    |R|/N ≥ (√η−√θ)² / (1+θ−2√(ηθ)).                         (1)

To see this take H=G(B)^(1/2), u=Hv/‖Hv‖ and w=Hu/√χ. Then ‖w‖≤1, |v*w|≥√η and |w_x|²≤ν_x(B)/χ by Cauchy–Schwarz. With ρ=|R|/N, the squared norm b on the complement is at most (1−ρ)θ. The overlap is at most √((1−ρ)b)+√(ρ(1−b)). This increases up to b=1−ρ. Thus

    √η ≤ (1−ρ)√θ + √(ρ(1−(1−ρ)θ)).

Subtract the first term (the difference is positive) and square. The terms in ρ² cancel and give (1). The bound is sharp given just positivity, the static norm and flatness. At rational attainable ρ in (0,1) take G(B)=χ ww*, with w phase-aligned to v, low amplitudes √(θ/N) and equal high amplitudes that saturate the norm. This yields equality for the corresponding η. For instance N=13, θ=1/16, η=1/4 gives one high site and twelve at threshold. Sharpness here concerns matrices with these constraints. A local Hamiltonian has additional structure. Even the fixed-charge null vector can be imposed on a doubled example by assigning opposite mode phases to identical copies of the profile and rescaling by 1/√2.

## A band of wave numbers

Let the N by M matrix V have orthonormal columns and let every row have squared norm at most κM/N. For distinct Fourier modes κ=1. Suppose Tr(V*G(B)V)≥m M. For 0<λ<1 let R now be the sites with ν_x(B)>λmM/N. Then

    |R|/N ≥ (1−√λ)² m/(χκ).                                   (2)

Indeed ‖HV‖_HS≥√(mM). Split V into its low- and high-site rows using coordinate projections P. The former term has Hilbert–Schmidt norm at most ‖H P_low‖_HS ‖V‖_op ≤√(λmM), by summing the low diagonal entries. The latter is at most ‖H‖_op ‖P_high V‖_HS ≤√(χκM |R|/N). The triangle inequality gives (2). The number of persistent orthogonal modes is a dynamical input. It cannot be inferred merely from the relaxation time of the slowest mode.

## Consequences for a thermodynamic limit

Consider a sequence with uniformly bounded χ, s≥s₀>0 and A(T_L)≥s/2 at times comparable to L^z. Taking m=s₀/3 in (1), a size-independent positive fraction of sites has local mass strictly above c/L^d in the shrinking window |ω|≤4/T_L. The mean density per unit frequency in this window at those sites exceeds a constant times L^(z−d). If the late test also holds with fixed K, the same statement applies on the annulus with m=s₀/4. A putative bound ν_x([−Ω,Ω])≤C Ω^γ, uniform down to Ω=4/T_L on all except o(N) sites, contradicts this conclusion whenever zγ>d. In one dimension γ=1/2 already excludes z>2. With the extra hypothesis M/N≥a Ω^(d/z) on a family of shrinking bands and a uniform lower bound on mean in-band mode weight, (2) forces mass of order at least Ω^(d/z) on a positive fraction of all sites. The sites may depend on size and sample.

These conclusions are directly about weighted squared matrix elements summed over energy bins. Relating a cap to an off-diagonal ETH envelope additionally requires compatible symmetry sectors, controlled level counting in the bin and bounded bin averages of the normalized ETH residuals with the corresponding weights. Smoothness at each fixed system size allows a peak with height increasing with L. The result excludes the specified uniform spectral cap. It neither constructs a finite-range Hamiltonian satisfying ETH and asymptotic subdiffusion nor rules out the general size-dependent ETH ansatz.

Luitz and Bar Lev related anomalous transport to the averaged low-frequency matrix-element variance in a disordered chain. Hydrodynamic projections and their connection with ETH singularities are also established. Our claim is the finite-volume site-fraction bound with a sharp one-mode constant and an optional positive-frequency-scale annulus. Its hypotheses can be tested without translation symmetry, a specific line shape or an infinite-volume fit. [Luitz and Bar Lev](https://arxiv.org/abs/1607.01012) · [Hydrodynamics and the ETH](https://arxiv.org/abs/2405.16975) · [Localization review cited by the problem](https://arxiv.org/abs/2403.07111)
