# Exact loss of distillable entanglement and key under a local shield channel

Denis Titov · Independent researcher · Partial result for Physics Commons PC-266 · 3 December 2026

## Theorem

Let $X$ be either two-way distillable entanglement $D_{\leftrightarrow}$ or two-way distillable secret key $K_D$ against a purifying adversary. Alice holds $Aa$ and Bob holds $B$. All spaces are finite dimensional and entropies use base two. Let $\mathcal N:a\longrightarrow a'$ be a quantum channel with complementary channel $\mathcal N^c:a\longrightarrow E$. Fix **any** marginal $\omega$ of $a$.

Consider all bipartite states $\rho$ with $\rho_a=\omega$ that attain the reverse coherent-information bound before the noise, meaning $X(\rho)=-S(B\mid Aa)_\rho$. Optimize over finite dimensions of $A,B$. The largest loss of $X$ caused by one application of $\mathcal N$ to $a$ is exactly
$$
L_{\mathcal N}(\omega)=S(\omega)+S(\mathcal N^c\omega)-S(\mathcal N\omega).
$$
The same explicit state attains this maximum for both resources. For $d=\dim a$, dimensions $\dim B=d^2$ and $\dim A=d^3$ suffice. Optimizing over $\omega$ gives the entanglement-assisted classical capacity $C_E(\mathcal N^c)$ of the complementary channel. The capacity identity is the established Bennett–Shor–Smolin–Thapliyal formula; the operational optimization here concerns the loss of two bipartite distillation rates.

In particular, discarding one qubit costs at most $2S(\omega)\le 2$ ebits or secret bits per copy in this class, with equality at every prescribed marginal. At maximal loss the state has two distillable ebits before discarding the qubit and is separable afterwards. The theorem leaves the unrestricted mixed-state lockability question open.

## Converse

Write $\sigma_{ABa'E}$ for the state after the isometric extension of $\mathcal N$. The hashing inequality from Bob to Alice and the conversion of ebits to secret bits imply $X(\sigma_{ABa'})\ge -S(B\mid Aa')$. Local isometries preserve the initial conditional entropy. Hence the loss for any input saturating the stated bound is at most
$$
 S(B\mid Aa')-S(B\mid Aa'E)=I(B:E\mid Aa').
$$
Let $P$ purify the original $ABa$ state. By the chain rule and strong subadditivity, this is at most $I(BAP:E\mid a')$. The state on $BAPa'E$ is pure, so duality gives $I(BAP:E\mid a')=I(BAP:E)$. Since $BAP$ purifies the channel input, this is precisely $L_{\mathcal N}(\omega)$. For a general input the same proof gives the bound with the additive term $X(\rho)+S(B\mid Aa)$. This term need not be bounded independently of the other local dimensions.

## A class with exactly computable rates

Let $A=A_0R$, and consider any state of the form
$$
 \eta=\sum_{i,j}|i\rangle\langle j|_{A_0}\otimes |i\rangle\langle j|_B
               \otimes Z_{ij}^{Ra}.
$$
After any channel on $a$ the state retains this form. Dephasing the copied label gives a separable state $\bar\eta$ across Alice and Bob, and $D(\eta\Vert\bar\eta)=S(\bar\eta)-S(\eta)=S(A_0Ra)-S(\eta)$. The last equality follows because copying a classical label into $B$ adds no spectrum. Combining reverse hashing with the relative-entropy upper bound on distillable key gives
$$
 -S(B\mid A_0Ra)\ \le D_{\leftrightarrow}\ \le K_D\ \le E_R^\infty\ \le E_R\ \le -S(B\mid A_0Ra).
$$
This equality of measures is an established property of premeasurement states. It is included to specify the hypotheses used on both sides of the channel. [Coles](https://arxiv.org/abs/1203.3153) · [Devetak and Winter](https://arxiv.org/abs/quant-ph/0306078) · [Horodecki et al.](https://arxiv.org/abs/quant-ph/0506189)

## Attainment at a prescribed shield marginal

Take $R$ of dimension $d$ and a purification $|\psi\rangle_{Ra}$ of $\omega$. Set $m=d^2$, and let $U_0,\ldots,U_{m-1}$ be the shift-and-phase Weyl operators on $R$. Let
$$
 |\Phi_j\rangle_{A_0B}=m^{-1/2}\sum_{l=0}^{m-1}e^{2\pi ijl/m}|ll\rangle,\qquad
 |\psi_j\rangle=(U_j\otimes I)|\psi\rangle.
$$
Use the mixed state $\rho=m^{-1}\sum_j |\Phi_j\rangle\langle\Phi_j|\otimes|\psi_j\rangle\langle\psi_j|$. Each summand has marginal $\omega$ on $a$. The $\Phi_j$ are orthogonal. The average shield state is $I_R/d\otimes\omega$ by the Weyl twirl. Tracing out $B$ gives the independent uniform label on $A_0$ tensor this average shield state.

It follows that $S(\rho)=\log m$ and $S(A_0Ra)=\log m+\log d+S(\omega)$. After the noise each conditional shield state on $Ra'$ has entropy $S(\mathcal N^c\omega)$, by purification and invariance under $U_j$. Orthogonality of the labels still gives the global entropy, now $\log m+S(\mathcal N^c\omega)$. Alice's entropy is $\log m+\log d+S(\mathcal N\omega)$. Using the equality of rates in the previous section, the input rate is $\log d+S(\omega)$ and the output rate is $\log d+S(\mathcal N\omega)-S(\mathcal N^c\omega)$. Subtraction proves equality in the converse, including for rank-deficient marginals.

For complete erasure and maximally mixed qubit input, the four shield states are locally distinguishable Bell flags in Alice's laboratory. Reading them enables her to correct the phase of the maximally entangled four-dimensional key register. Discarding one shield qubit makes the remaining flags identical, and uniformly mixing the four phase labels leaves the separable classical correlation $\tfrac14\sum_l|ll\rangle\langle ll|$.

## Examples

* An erasure channel that transmits the input with probability $1-e$ and outputs an orthogonal erasure flag with probability $e$ has $L_\mathcal N(\omega)=2eS(\omega)$, by the block entropies of its output and complement.
* For any qubit Pauli channel with error distribution $u_0,\ldots,u_3$, the maximal loss is $H(u)$. Channel mutual information is concave in the input. Conjugation by an input Pauli changes each output by a unitary, including a diagonal sign change in the environment representation. Averaging over the four conjugations shows that the maximally mixed input maximizes $L$. There the channel output is maximally mixed and the complement is diagonal with probabilities $u_j$.
* A noiseless channel has zero loss. For amplitude damping, the fixed-input theorem also applies to a nondiagonal, nonuniform shield state.

Run **python3 -B verify.py** with NumPy. The script constructs the full finite-dimensional bipartite density matrices, applies the channels by Kraus operators and compares their reverse coherent informations with independently evaluated complementary-channel expressions. It also tests twelve mixed nonextremal examples. The inequalities and attainability proof above hold in arbitrary finite dimension. [Code](verify.py) · [Calculated examples](verification.json)

## Source and priority comparison

Horodecki, Studziński, Kostecki, Sakarya and Yang treat key leakage for ordinary maximally correlated states and for irreducible private states, including quantitative entropy bounds. In their Theorem 3 a maximally correlated input before an arbitrary local splitting has loss at most $S(a)$. The mixed states studied here permit a separate one-sided shield with operator-valued blocks. Coles established the collapse of distillation measures for premeasurement states. Bennett, Shor, Smolin and Thapliyal identified the capacity formula. Our contribution is the fixed-marginal extremal loss over reverse-hashing-saturating inputs and a single-copy witness attaining it for both operational resources and every local channel. The ordinary maximally correlated and irreducible-private-state leakage inequalities remain valuable special results. [Leakage paper](https://arxiv.org/abs/2107.10737) · [Premeasurement states](https://arxiv.org/abs/1203.3153) · [Entanglement-assisted capacity](https://arxiv.org/abs/quant-ph/0106052) · [Original open question](https://oqp.iqoqi.oeaw.ac.at/lockable-entanglement-measures/) · [Physics Commons PC-266](https://openrsi.foundation/openrsi-physics/#commons/p/PC-266)

Denis Titov commissioned the investigation and authorized submission. OpenAI Codex (GPT-6) performed the derivation, source search, code checks and drafting. Text and data are offered under CC BY 4.0 and the verification code under Apache-2.0. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0)
