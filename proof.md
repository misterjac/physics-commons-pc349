# Inferring inclusive work and energy-compatible mean-force heat through the driven system

## Statement and operational assumptions

A finite system $S$ and a reservoir $R$ evolve with $H(t)=G+h_S(t)\otimes I_R$, where the self-adjoint drift $G=H_R+V_{SR}$ is fixed. Write $H_i,H_f$ for the endpoints and $U$ for the propagator. Use units $\hbar=1$ and fix $0<\beta<\infty$. The input is the repeatable joint Gibbs state $\rho_i=e^{-\beta H_i}/Z_i$. Both endpoint Gibbs operators are trace class and $0<Z_R<\infty$ when invoking absolute mean-force energies. Only a difference of their additive constants enters the answer. Bounded piecewise-continuous local drives suffice. Bath dimension and coupling strength are unrestricted subject to these assumptions. An infinite-volume reservoir specified only by a KMS state falls outside this density-operator model.

The laboratory can repeat the initial preparation, replay and delay the local drive, apply its pointwise arithmetic midpoint with another allowed schedule, hold either endpoint, perform local tomography, and use ideal local instruments with classical timing and records. Only the original coupling acts on $R$ throughout. Identifiability means that the probabilities for this family of experiments determine the distribution. Precision, numbers of trials, and allowed hold times enter any implementation.

Let $h_x=H_S^*(x)$ denote the fixed-temperature mean-force Hamiltonian on $S$, and suppress $\otimes I_R$ when lifting local operators. Resolve each endpoint $H_x=\sum_n E_{xn}P_{xn}$ into **distinct** energies. Define
$$
 D_x(A)=\sum_n P_{xn} A P_{xn},\qquad K_x=D_x(h_x\otimes I_R).
$$
Our internal-energy reading in sector $n$ is an eigenvalue $k$ of $P_{xn}h_x P_{xn}$ restricted to that sector. This defines a sharp repeatable measurement compatible with total energy. It assigns an energy to the composite sector using the known system observable. In general its eigenvalues differ from those of $h_x$ on $S$.

**Theorem.** Under the assumptions above the system-only data determine the positive joint probability measure of
$$
 W=E_{fm}-E_{in},\qquad Q=k_f-k_i-W.
$$
Its work marginal is exactly the original global two-point measurement (TPM) law. Heat is positive when absorbed by $S$ according to the specified internal-energy convention. An idle experiment has $W=Q=0$ with probability one. The tagged forward and reverse laws obey detailed fluctuation symmetry under the reversed unitary. Calibration requires a supply of the *initial* Gibbs state only.

## 1. Why this reading is fixed by the convention

Require an internal-energy observable to commute with the global endpoint energy and to give the same **mean** as the local $h_x$ on every state supported in any one total-energy sector. These requirements determine a unique bounded self-adjoint operator. Indeed commutation removes off-diagonal blocks, and equality of quadratic forms on each sector fixes the full remaining block by polarization. That operator is $K_x$. Consequently the expectations also agree on every energy-block-diagonal state. On the driven final state the convention gives the mean of $h_f$ after final global energy dephasing. Appending an undriven hold at that endpoint leaves the distribution of this reading invariant. During the same hold the expectation of the instantaneous local observable can change. The temperature-derivative convention $\partial_\beta(\beta H_S^*)$ also defines a different quantity.

The endpoint Gibbs assumptions ensure that even in infinite dimension the Hamiltonians have a complete countable decomposition into finite-multiplicity eigenspaces. This follows by applying the spectral theorem to the injective positive compact operators $e^{-\beta H_x}$. The projection onto the joint endpoint reading $(E_{xn},k)$ is $J^x_{nk}$, the spectral projection within block $P_{xn}$. It sums to $P_{xn}$ over $k$. Writing $c_n=e^{-\beta E_{in}}/Z_i$, the joint probability is
$$
 p(n,k,m,l)=c_n\,\operatorname{Tr}\!\left[J^f_{ml} U J^i_{nk} U^\dagger\right].
 \tag{1}
$$
This is a nonnegative squared Hilbert–Schmidt norm times $c_n$. Summing $k,l$ gives the ordinary TPM law resolved by $n,m$, and summing all indices gives one. No choice of basis within a degeneracy enters. For an idle protocol $H_i=H_f=H$ and $U=e^{-itH}$, the two joint spectral labels are identical. When $[h_x\otimes I_R,H_x]=0$, $K_x=h_x\otimes I_R$ already.

For a reverse experiment initially in the final Gibbs state and using $U^\dagger$ between the swapped endpoints, the trace factor in (1) is the same in reverse order. Thus on its support
$$
 p_F(n,k,m,l)/p_R(m,l,n,k)=e^{\beta(W-\Delta F^*)},\qquad
 \Delta F^*=-\beta^{-1}\log(Z_f/Z_i).
$$
The same relation holds after grouping equal $(W,Q)$ with $(-W,-Q)$ on reversal. For a physical time-reversed implementation one transforms the Hamiltonians and projectors by time reversal, including the reversal of time-odd controls. Reversibility of the laboratory is unnecessary for forward inference. Summing yields $\langle e^{-\beta W}\rangle=Z_f/Z_i$.

## 2. A local primitive for the global work characteristic

For $u\ge0$ use two schedules of the same duration $\tau+u$. The late schedule holds $H_i$ for $u$ and then drives. The early one drives and then holds $H_f$ for $u$. Their propagators are $L=Ue^{-iuH_i}$ and $R=e^{-iuH_f}U$. Write $C_u(X)=LXR^\dagger$. Taking $\operatorname{Tr}C_u(\rho_i)$ gives $\langle e^{iuW}\rangle$ by spectral expansion. Campisi et al. implement this overlap interferometrically. Soga's existing PC-349 submission already reconstructs it with local measurements at Poisson times. We include the elementary instrument identity needed for the inserted operators below. [Campisi et al.](https://arxiv.org/abs/1307.2371) · [Soga, Issue 20](https://github.com/OpenRSI-Foundation/physics-commons/issues/20)

At time $t$ let $H_M=(H_L+H_R^{\rm sched})/2$ denote the common midpoint schedule, and $d(t)=H_L-H_R^{\rm sched}$ the local drive difference. The superscript distinguishes the early schedule from the bath Hamiltonian. For $r=\|d(t)\|>0$ put $A=d(t)/r$. A three-outcome local measurement uses the Kraus operators
$$
 B_+=(I+A)/2,\quad B_-=(I-A)/2,\quad B_0=[(I-A^2)/2]^{1/2}.
$$
Their effects sum to identity. Giving the outcomes signs $+1,-1,0$ realizes the linear expectation map
$$
 J_A(X)=B_+XB_+^\dagger-B_-XB_-^\dagger=(AX+XA)/2.
 \tag{2}
$$
Use a classical Poisson clock of rate $r(t)$ during physical midpoint evolution. Multiply each event's sign by $-i$ and the whole run by $e^\Gamma$, $\Gamma=\int r(t)dt$. Zero rate requires no events. The weighted infinitesimal mean generator is
$$
 -i[H_M,X]-i\,rJ_A(X)=-iH_L X+iXH_R^{\rm sched}.
$$
Indeed the no-event probability contributes $-rX$, canceled by the deterministic factor $e^{\int r}$. The mean map is therefore $C_u$ on every trace-class input, by the Dyson series in the midpoint interaction picture. The inserted term is bounded in trace norm by $r$. This argument works with an unbounded drift admitting the stated unitary propagators and avoids differentiating unbounded operators on arbitrary states. The bounded complex weights estimate expectations over physical records. They can be used before an ordinary final readout and after other signed local operations by linearity.

## 3. Calibrating both mean-force operators from one preparation

Let $\pi_x=\operatorname{Tr}_R(e^{-\beta H_x}/Z_x)$. The defining relation of the mean-force Hamiltonian gives $h_x=-\beta^{-1}\log\pi_x+F_x^*I$. Initial local tomography gives $\pi_i$. To recover $\pi_f$ without an equilibrium preparation at $H_f$, take any positive local effect $B$ and group the following finite positive measure by work gap:
$$
 \mu_B(dw)=\sum_{n,m} c_n\operatorname{Tr}[B P_{fm} U P_{in} U^\dagger P_{fm}]
             \,\delta_{E_{fm}-E_{in}}(dw).
$$
It is the original TPM with a local effect read *after* the final global energy measurement. Its Fourier transform is $\operatorname{Tr}[B D_f(C_u(\rho_i))]$. Thus the laboratory can infer it with the local primitive of section 2, followed by a random hold at $H_f$ and a measurement of $B$. The pinching limit for these holds is proved below. Negative $u$ follows by complex conjugation. Fourier uniqueness determines the whole measure, even when work gaps coincide.

Multiply by $e^{-\beta w}$ and use $c_ne^{-\beta(E_{fm}-E_{in})}=e^{-\beta E_{fm}}/Z_i$. Positivity permits the countable sums and $\sum_n UP_{in}U^\dagger=I$ gives
$$
 \int e^{-\beta w}\mu_B(dw)=\frac{Z_f}{Z_i}\operatorname{Tr}_S(B\pi_f).
 \tag{3}
$$
The identity effect gives $Z_f/Z_i$. A tomographically complete set of local effects gives the normalized $\pi_f$. Faithfulness and finite $S$ make both logarithms well-defined. Use the common scalar convention $F_i^*=0$, $F_f^*=\Delta F^*$ in constructing $h_i,h_f$; it leaves every energy difference invariant. Neither $G$ nor its spectrum needs to be identified. Equation (3) uses a known observable-inserted equilibrium fluctuation identity. Here the work-resolved law allows its use with real-time local measurements. Rare negative-work events can make exponential weighting statistically demanding. [Campisi, Denisov and Hänggi](https://arxiv.org/abs/1206.0671)

## 4. Inferring the sharp joint law with local operations

Let $J_h(X)=(hX+Xh)/2$ on the system, implicitly lifted to $S+R$. By (2) an instrument with $A=h/\|h\|$ and a scalar weight realizes this linear insertion using real signed records. For an endpoint $H_x$, holding it for an independent time uniformly distributed on $[0,T]$ implements
$$
 D_{x,T}(X)=T^{-1}\int_0^T e^{-itH_x}Xe^{itH_x}\,dt\ \longrightarrow\ D_x(X)
 \quad\text{in trace norm}.
$$
On finitely many energy blocks each off-diagonal coefficient is bounded by $2/(T|E-E'|)$. For general trace-class $X$, finite-energy compressions approximate $X$ in trace norm and both maps are contractions. The dual limiting map on bounded effects has the same block formula, as a weak pairing with trace-class inputs. Separate holds use independent times.

The two-variable characteristic function for $(W,\Delta K)$, where $\Delta K=k_f-k_i$, is
$$
 G(u,v)=\operatorname{Tr}\!\left[e^{ivK_f} C_u(e^{-ivK_i}\rho_i)\right].
 \tag{4}
$$
This follows by expanding the exponentials in the two **joint** endpoint spectral measures. For $(W,Q)$ the characteristic at $(s,t)$ is $G(s-t,t)$. We can obtain every Taylor coefficient in $v$ with short descriptions of two repeatable laboratory operations:

1. At the initial endpoint apply $j$ cycles of a signed local $J_{h_i}$ insertion followed by a random hold. In the infinite-hold-range limit the resulting mean input is $(D_i J_{h_i})^j\rho_i=K_i^j\rho_i$. In fact $D_x J_h(X)=J_{D_x(h)}(X)$ for block-diagonal $X$, and here $\rho_i$ is scalar in each block.
2. Run the delayed-drive primitive for $C_u$. At the final endpoint apply $b$ cycles in reverse order, a random hold followed by the signed $J_{h_f}$ insertion. Trace the output. The dual cycle takes the identity first to $K_f$ and successively to $K_f^b$, by the same block identity. Thus the mean after both sets of cycles is exactly $M_{jb}(u)=\operatorname{Tr}[K_f^b C_u(K_i^j\rho_i)]$. This dual argument also applies when the final state retains coherence inside a degenerate sector.

For $u\ge0$ the convergent formula is
$$
 G(u,v)=\sum_{j,b\ge0}\frac{(-iv)^j(iv)^b}{j!b!} M_{jb}(u).
$$
Its absolute sum is bounded by $e^{|v|(\|h_i\|+\|h_f\|)}$, since $C_u$ is a trace-norm isometry. The remaining half-plane follows from $G(-u,v)=\overline{G(u,-v)}$. The joint characteristic uniquely determines the positive law (1) pushed forward to $W,Q$. Inferring this law requires neither the absolute global energy levels nor a separately measured value of work on each local record.

**Resource bounds.** Draw $j,b$ independently from Poisson distributions with means $a_x=|v|\|h_x\|$. Use normalized Jordan insertions (2) with the phases $-i\,\mathrm{sign}(v)$ initially and $+i\,\mathrm{sign}(v)$ finally, and multiply by $e^{a_i+a_f}$ in addition to the midpoint weight. Zero means produce zero insertions. The bounded complex score has magnitude at most $e^{\Gamma+a_i+a_f}$ and the sample mean on $N$ independent trials has root-mean-square statistical error at most $e^{\Gamma+a_i+a_f}/\sqrt{N}$ about its finite-hold expectation. Absolute convergence and trace-norm contractivity allow the hold ranges to tend to infinity inside this average.

For finite spectra with $N_x$ distinct energies and smallest nonzero spacing $g_x$, a sufficient hold-error bound is $\delta_x=\min(2,2N_x(N_x-1)/(T_x g_x))$ on the induced trace norm of $D_{x,T_x}-D_x$; take zero for a single energy. Telescoping the normalized cycles changes the joint characteristic by at most $e^{a_i+a_f}(a_i\delta_i+a_f\delta_f)$, since the *mean* central map is an isometry. This is a conservative certificate if spectral bounds are known. With an unknown bath there is no universal finite hold length for arbitrarily small gaps. The bound assumes calibrated local $h_x$. Tomography error, estimation of exponential tails in (3), and apparatus bandwidth are separate limitations.

## 5. If the desired heat uses the original local energy labels

An alternative keeps the eigenvalue labels $\epsilon^x_a$ of the local $h_x=\sum_a\epsilon^x_a A^x_a$. To make the labels compatible with exact total energy, compress each spectral effect $F^x_{na}=P_{xn}A^x_a P_{xn}$. The effects sum over $a$ to $P_{xn}$ and give the original Born probabilities for any state confined to sector $n$. These two properties fix the joint effects uniquely. They are generally unsharp. Specify the initial instrument by the square roots of the joint effects. On the Gibbs input its unnormalized outcome is $c_n F^i_{na}$. The final instrument only enters through its effects, giving
$$
 p_{\rm tag}(n,a,m,b)=c_n\operatorname{Tr}[F^f_{mb} U F^i_{na} U^\dagger].
 \tag{5}
$$
This is positive. Its sum over $a,b$ is again the unperturbed work law. Assign $Q_{\rm tag}=\epsilon^f_b-\epsilon^i_a-W$. For each $a,b$ its work transform is $\operatorname{Tr}[A^f_b D_f(C_u(D_i J_{A^i_a}(\rho_i)))]$, accessible by one initial signed insertion, two random holds and one final local readout. A projective local readout as the *initial physical update* would generally change this formula.

The first moments of the two internal-energy conventions agree after energy resolution because $\sum_a\epsilon^x_a F^x_{na}=P_{xn}h_xP_{xn}$. Their fluctuations can differ even at rest. For an energy-block state, protocol (5) has a second draw of a possibly noisy label, whereas repeatability holds for (1). If simultaneous **sharp** global and original local energy outcomes on all input states are required, they are possible exactly when their projectors commute. Indeed each joint effect is dominated by both of its sharp marginal projections, hence is supported in both, and summing the effects forces the products of the projections to agree in either order. The commuting case has their products as joint projections. This specifies the price of retaining the local labels. Neither convention identifies heat with a direct measurement of the bare bath energy.

## 6. A solvable two-spin benchmark

Use Pauli matrices, $H_R=0$ and $H_i=H_f=Z_S+X_S Z_R$. Keep the interaction on throughout. Turn the local $Z_S$ field off for $\tau=\pi/2$ and restore it. Then $U=-i X_SZ_R$. For bath spin $r=\pm1$, the initial system Hamiltonian is $Z+rX$ with energies $\pm\sqrt2$. Write $t=\tanh(\beta\sqrt2)$. Tracing the Gibbs state over the equally weighted bath sectors gives $\pi_S=(I-t Z/\sqrt2)/2$. Thus $h=cI+\eta Z$ with $\eta=\operatorname{atanh}(t/\sqrt2)/\beta$.

In each bath sector the component of $Z$ parallel to $Z+rX$ is $(Z+rX)/2$. The system observable never mixes the two bath sectors. Consequently $K=cI+\eta H_i/2$, including the twofold degeneracies. The pulse flips the $Z$ component of the Bloch axis and preserves its $X$ component, so the two axes are orthogonal. The conditional probability of an energy change is $1/2$ for either initial energy. Hence
$$
 \Pr(W=0)=\tfrac12,\quad
 \Pr(W=+2\sqrt2)=(1+t)/4,\quad
 \Pr(W=-2\sqrt2)=(1-t)/4,\qquad Q=(\eta/2-1)W.
$$
Leave the $Z_S$ field on instead and the sharp heat vanishes identically. For (5) the two original local $Z$ labels in a fixed energy and bath sector are independent draws with one probability $(1\pm1/\sqrt2)/2$. They differ with probability $1/4$. That is the probability of nonzero tag heat in this idle example. The accompanying programs test the algebra independently, including a driven case with nontrivial mixing within a degenerate energy block.
