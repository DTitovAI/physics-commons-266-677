# How much dissipation a three-color Brownian milestone sensor retains

Denis Titov · Independent researcher · Partial result for Physics Commons PC-677 · 3 December 2026

## Result

A particle with constant nonzero drift passes equally spaced milestones on a circle. The detector records the color of each newly reached neighboring site and the time since the preceding detection. For the twelve-site motif below, the entire stationary record has a strictly positive relative-entropy rate strictly below the microscopic rate, for every nonzero drift. At clockwise passage probability $3/4$, the observable rate lies between $0.0391$ and $0.1547$ nats per passage. The microscopic rate is $\tfrac12\log 3=0.549306\ldots$.

Holding the circumference, drift and diffusivity fixed, repeat the same motif on increasingly fine grids. The lower limit of the observable fraction is at least $0.0642$ and its upper limit is at most $0.3319$. This is a statement about the full time series at each spacing. The detector reuses the same colors throughout the ring. The scientific distinction is between improving the spacing of the physical milestones and improving the positional information carried by a color.

## Sensor and microscopic law

Let $dX=v\,dt+\sqrt{2D}\,dW$ on a circle of length $L=12ra$, with $D,a>0$ and positive integer $r$. Start in the uniform stationary law. Write $b=va/(2D)$, $p=e^b/(2\cosh b)$, $q=1-p$. Alternate a separator $C$ with successive bits of the circular word $001011$, repeated $r$ times. Thus one period reads $0,C,0,C,1,C,0,C,1,C,1,C$. A detection occurs upon the first visit to a milestone different from the last one. Adjacent sites always carry different colors.

From a detected milestone, the signs of successive steps are iid with probabilities $(p,q)$. The holding times are iid and independent of all signs. One way to see the independence is to tilt the stopped zero-drift Brownian law by $\exp(v\Delta X/(2D)-v^2\tau/(4D))$. At zero drift, reflection makes the exit sign fair and independent of the exit time. The tilt factors into a function of each variable. Reflection also shows that the holding law is identical for $b$ and $-b$. Its mean, from the exit-time boundary value problem on $(-a,a)$, is $(a/v)\tanh b$.

The stationary reversed microscopic diffusion has drift $-v$. Compare the same sensor applied under both laws. At a milestone the forward/reverse log likelihood of a hidden $k$-step path with signed displacement $S$ in lattice units is $2bS$. The microscopic mean per step is $s=2b\tanh b$ and $s/E\tau=v^2/D$. The independent holding times carry no forward/reverse log likelihood and multiply both rates by the same event intensity when converted to physical time. In a stationary time window the first site visited is uniform and independent of the first-hit time by translation. Its first-hit time has the same law under either drift by reflection. The final unfinished waiting interval has the same survival factor. The number of subsequent completions is independent of their signs, obeys the renewal law of large numbers and has mean asymptotic to $T/E\tau$. The per-event divergences grow at most linearly by data processing. These facts also give the rates for fixed-duration windows. Only this specified detection record is used.

Choose time zero at a bit, which costs at most one separator at a boundary. The initial bit-site index $i$ is uniform modulo six. Two microscopic steps give one step on these indices with increments $-1,0,+1$ of respective probabilities $q^2,2pq,p^2$. This chain is primitive for $0<p<1$. The bit observations preserve the full color word up to the initial phase and an end separator. Relative entropy per microscopic step will be written $s_Y$. Its limit exists. In fact every conditional future word probability under the reverse law is at most six times its stationary probability, since the initial distribution of its hidden site is a probability vector and the stationary vector is uniform. The negative expected log probability of concatenated words is therefore superadditive up to $\log 6$. It is bounded linearly since any feasible path has probability bounded below exponentially in its length. The ordinary stationary entropy rate exists by subadditivity. Their difference gives the relative-entropy rate.

## A strictly positive, strictly incomplete rate

The probability of the four-bit word $0101$ minus that of its reverse $1010$ is $(p^6-q^6)/6$. Indeed the word requires three nonzero moves of the bit-site chain. Counting starting sites and oriented paths gives multiplicities $0,4,4,1$ in order of zero through three positive moves. Reversing time exchanges $p$ and $q$. A discrepancy of a single word can be turned into a rate bound as follows.

Use blocks of $h$ bit moves sharing a boundary site, so each consumes $k=2h$ physical passages. For a real statistic $g(w)$ of its bit word let $m_b=E_b g$. Let the matrix $M_{-b}(t)_{ij}=E_{-b,i}[e^{tg(w)}1_{\{X_h=j\}}]$. Its Perron root is $\rho_{-b}(t)$. Applying the variational lower bound on relative entropy to the sum of the observed statistics and multiplying the tilted matrices over successive blocks gives
$$
s_Y\ \ge\ \big(t m_b-\log\rho_{-b}(t)\big)/k. \tag{1}
$$
The primitive matrix at $t=0$ has a simple eigenvalue one. Differentiation gives $(\log\rho_{-b})'(0)=m_{-b}$. For $h=3$ choose $g=1_{0101}-1_{1010}$. Its mean changes sign and is nonzero. A sufficiently small $t$ of the correct sign gives a positive bound in (1).

For an upper bound reveal the hidden index modulo six at each block boundary. The law of this enhanced record factors into hidden-endpoint and word kernels with uniform initial distribution. Its per-passage divergence is exactly
$$
U_k=D\big(P_b(i,w,j)\,\Vert\,P_{-b}(i,w,j)\big)/k. \tag{2}
$$
Data processing gives $s_Y\le U_k$. For $k=12$ start at physical site 2, numbering from zero. It carries bit 0, site 3 carries $C$, and site 4 carries bit 1. A clockwise lap of the twelve-site motif has a second lift obtained by reading every $0,C,1$ as sites $2,3,4$ respectively. Both paths start and finish at the same index modulo twelve. Their signed displacements are 12 and 0, so their likelihood ratios differ for $b\ne0$. Strict log-sum in this positive-probability cell gives $U_{12}<s$. Taking more data outside that block cannot remove the ambiguity since (2) already gives the boundary indices to the observer.

## Sharp identification within the homogeneous generator family

Suppose the sensor motif is known, while the pitch, number of repeats, signed drift and diffusivity may vary among homogeneous Brownian rings. The observed difference $\delta=\Pr(0101)-\Pr(1010)$ is obtained by starting at a bit and ignoring separators. The equation $p^6-(1-p)^6=6\delta$ identifies $p$ uniquely on $(0,1)$ because its derivative is $6[p^5+(1-p)^5]>0$. An unknown orientation only exchanges $p$ and $1-p$. The event intensity $\nu$ is read directly from the physical timestamps. Every compatible model in this family then has the same microscopic rate
$$
\sigma_{\mathrm{hom}}=\nu(2p-1)\log[p/(1-p)].
$$
Since the actual generator is a member, this is the attained sharp infimum within the specified family. The full observable path divergence can simultaneously be strictly smaller, as shown above. This inference needs only four successive bits and the mean count per unit time. It uses the homogeneous generator hypothesis. The formula that identifies $p$ in Soga's six-color model and the dependence on the admissible model class in Damböck's work provide related precedents.

## Weak-drive bounds from finite paths

At $b=0$ the score of a hidden $k$-passage path for parameter $b$ is $S$. For a word $w$ and an enhanced cell $c=(i,w,j)$ let
$$
g(w)=E_0[S\mid w],\quad A=E_0[g^2],\qquad B=E_0[E_0(S\mid c)^2].
$$
For fixed $k$ the following bounds hold:
$$
\frac{A}{k}\le\liminf_{b\to0}\frac{s_Y}{s}
\ \le\ \limsup_{b\to0}\frac{s_Y}{s}\le \frac{B}{k}. \tag{3}
$$

For the upper bound, a finite cell has score $E_0(S\mid c)$. The Taylor expansion of its relative entropy between $b$ and $-b$ gives $2b^2 B+O(|b|^3)$ for the enhanced block. Divide (2) by $s=2b^2+O(b^4)$.

For the lower bound, reversibility at zero bias makes $g$ antisymmetric under word reversal and $m_0=0$. Differentiation gives $m'_0=E_0[gS]=A$. Let $f(i)=E_0[g\mid X_0=i]$ and let $K$ be the hidden $h$-move transition matrix at zero bias. The conditional mean of the preceding block statistic given its end site is $-f(i)$. The Markov property therefore gives lag-$d$ covariance $-\langle f,K^{d-1}f\rangle$ for $d\ge1$, with the uniform inner product. The two-move bit-site kernel at equilibrium has diagonal $1/2$ and nearest-neighbor entries $1/4$ on a six-cycle. Its Fourier eigenvalues are nonnegative, and so are those of its power $K$. Thus the asymptotic variance $V$ per block is at most $A$. The centered covariances are summable by primitivity. The second $t$ derivative of $\log\rho_0(t)$ at zero equals $V$ by differentiation of the finite-matrix generating function and its simple leading eigenvalue. Apply (1) with $t=2b$. Analyticity near $(b,t)=(0,0)$ and $m_{-b}=-m_b$ give a numerator $(4A-2V)b^2+O(|b|^3)$. Division by $ks$ proves the lower bound in (3). No exchange of the infinite-record limit and a Fisher-information derivative is required.

For $k=24$ the rational enclosures in the verification program give $A/k>0.0642$ and $B/k<0.3319$. Taking $a=L/(12r)$ shows that (3) applies along the proposed spacing sequence. These are aliased sensors whose colors have macroscopically separated preimages. The statement does not assume nested observation partitions or uniformly shrinking preimage diameters.

## Fixed-drive certificate and reproducibility

At $p=3/4$, compute the stationary block word probabilities $F_w,R_w$ under the two drifts. In (1) set $g(w)=\log(F_w/R_w)$ and $t=1$. Every entry of $M_{-b}(1)$ is rational. An entrywise rational majorant and a positive test vector $x$ give the upper bound $\rho\le\max_i(Mx)_i/x_i$ with upward rounding. The expectation of $g$ is the finite-word divergence. This produces the lower bound on $s_Y$. Equation (2) supplies the upper bound. The certified interval from $k=24$ is $(0.0391,0.1547)$ nats per passage.

Run **python3 -B verify.py** in this directory. The script aggregates exact counts, signed displacements and both biased weights. Independent direct enumeration tests the aggregation through twelve microscopic passages. The 24-passage calculation includes 8,192 bit words and 73,620 endpoint-word cells. The log enclosures use range reduction and a rational atanh series. All four stated decimal thresholds are certified by integer or rational comparisons. [Verification code](verify.py) · [Reference output](verification.json)

## Relation to the open problem

The observable rate gives a model-free lower bound for any compatible dynamics with this physical reversal and record. The strict upper bounds here apply to the rate visible in that record relative to the specified Brownian generator. The infimum of microscopic dissipation over *all* compatible generators remains open. In particular, time-symmetric data can constrain other model classes.

Roldán and Parrondo studied path divergences and numerical hidden-state estimates. Fritz and Seifert derived waiting-time inequalities without Markovian events. Blom et al. analyzed milestoning estimators and hidden dissipation. Arola-Fernández and Lacasa studied symbolic irreversibility order. The new calculation here is the finite-certificate, two-sided full-record rate bound for the aliased motif and its persistent visible **and** hidden fractions at vanishing milestone spacing. [Roldán and Parrondo](https://arxiv.org/abs/1201.5613) · [Fritz and Seifert](https://arxiv.org/abs/2603.05170) · [Blom et al.](https://arxiv.org/abs/2310.06833) · [Arola-Fernández and Lacasa](https://arxiv.org/abs/2303.11868)

Soga's six-color construction recovers the full rate at each chosen onset depth. Damböck treats the least compatible dissipation for specified classes, a direction-blind passage clock and spatially localizing observations, including recovery using identifiable planes. Our sensor registers the arrival colors and holding times while reusing the three labels. [Physics Commons PC-677](https://openrsi.foundation/openrsi-physics/#commons/p/PC-677) · [Previous issue 13](https://github.com/OpenRSI-Foundation/physics-commons/issues/13) · [Previous issue 124](https://github.com/OpenRSI-Foundation/physics-commons/issues/124)

Denis Titov commissioned the investigation and authorized submission. OpenAI Codex (GPT-6) performed the derivation, source search, verification and drafting. Text and data are offered under CC BY 4.0 and the verification code under Apache-2.0. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0)
