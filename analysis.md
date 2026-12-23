# What the clock comparison can exclude

## Data and estimand

[Goti et al.](https://arxiv.org/abs/2212.14242) measured the IT-Yb1 optical clock against the IT-CsF2 fountain at INRIM. Their [data release](https://doi.org/10.5281/zenodo.8348328) provides daily files of fractional ratios with modified Julian dates, 864 s bins and a validity flag. We use 3,211 maser-chain and 726 optical-to-microwave-chain bins. All have positive flags. Tags lie on a 0.01-day lattice from MJD 59387.57 to 59843.90. Measurements on the two chains do not duplicate any tag. They share the same two clocks.

We ask how large a single oscillation could be in these data. Periods of four to eight hours give within-day variation despite fitting one unknown constant per file. We retain precise relative timing across the gaps. A comparison of a single pair of species cannot establish the pattern across transitions required by [PC-401](https://openrsi.foundation/openrsi-physics/#commons/p/PC-401).

Let $t_i$ be the time in days relative to the midpoint of the extreme tags. Each recorded value is an unknown file offset, the average of a common fractional ratio signal at $t_i+\delta$, and an error. Each bin can have **its own fixed probability measure** on $|\delta|\le B/86400$ days. This includes isolated observations, incomplete filling and arbitrary nonnegative normalized averaging. We use $B=864$ s unless specified. The two shorter windows in the code are alternatives requiring stronger timing information.

This is an effective model. Unequal interrogation kernels for the two clocks can create a response that has no such representation for their ratio, especially near cancellation of coupling terms. Negative filter weights, uncompensated delays and oscillator feedback also need independent calibration. Our physical interpretation requires the effective response model.

## Error assumption and search

Sort all tag times across both chains. Start a new block at any gap of at least one day. There are 37 blocks and no file straddles a break. Let $P$ subtract the within-file mean in each of 116 files. For block $b=1,\ldots,37$ use sign $H_{hb}=(-1)^{\operatorname{popcount}(h\,\&\,b)}$ for $h=0,\ldots,63$. Bitwise XOR composes these transformations. The identity is row zero.

Conditional on the design, flags, averaging measures and any signal realization, assume that the joint law of the centered measurement errors $Pe$ is invariant under these transformations. Independent centrally symmetric block errors suffice. Within a block we allow correlated, heteroskedastic and non-Gaussian noise. Neither the archive nor a gap proves the required symmetry. In particular persistent oscillator drift, asymmetric outliers or data-dependent censoring may violate it. For the random-field calculation we also condition on the design independently of the field.

For a cell center $f_j$ in cycles/day, define $X$ with rows $(\cos 2\pi f_j t_i,\sin 2\pi f_j t_i)$. Partition $[3,6]$ into 30,000 equal cells of width $s=0.0001$. Under zero signal compute for every sign row

$$
T_h=\max_j\frac{\|X^T P H_h y\|_2}{\|P X\|_F},
$$

where $H_h$ here denotes the corresponding diagonal sign matrix. The fraction of rows with $T_h\ge T_0$ is a valid conservative null p-value by finite group invariance. The same maximization in every row accounts for searching this grid. The maximum in the observed series is at 5.95175 cycles/day and **40 of 64** maxima reach or exceed it. There is no significant signal in this test. This is a grid search statistic. The upper limits below include the intervals between grid points.

## Inverting the signs for a coherent tone

Suppose the unaveraged signal is $A(\cos 2\pi ft,\sin 2\pi ft)u$ for a fixed unit vector $u$, unknown $A\ge0$ and frequency $f$ anywhere in the band. Work at the center $f_j$ of a cell containing the true frequency. In this cell the averaged design differs from $X$ by a matrix $E$ with every row of norm at most

$$
\epsilon=2\pi\left[\tfrac{s}{2}\max_i|t_i|+(f_j+s/2)B/86400\right].
$$

Indeed, chord length is at most phase distance, and averaging preserves the bound.

Define the unobserved scalar scores $R_h=u^T X^T P H_h e$. With probability at least $61/64$, at least three other rows have $R_h\le R_0$. To see this, relabel the noise by a uniformly chosen group element. It has the same law, and the score list is permuted, with every entry equally likely to be the new identity. At most three entries can have fewer than three other entries below or tied with them. See also [Hemerik and Goeman](https://arxiv.org/abs/1411.7565) for finite-group inference.

For the negative blocks $J$ of any such row we have $u^T X_J^T P_J e_J\ge0$ by subtracting the two scores. Here $P$ acts separately on $J$ since whole files stay together. Write

$$
g_J=X_J^T P_J y_J,\qquad
x=\|P_J X_J u\|,\qquad a_J=\sigma_{\min}(P_J X_J),\qquad n_J=|J|
$$

with $n_J$ counting **observations**. Contractivity of $P_J$ and Cauchy–Schwarz give

$$
\|g_J\|\ge u^Tg_J\ge A x(x-\epsilon\sqrt{n_J}),\qquad x\ge a_J.
$$

Put $L_J=a_J-\epsilon\sqrt{n_J}$. If $L_J>0$, then $A\le U_J=\|g_J\|/(a_J L_J)$. Use $+\infty$ otherwise. We do not know which rows satisfy the score inequality. Taking the **third largest** of the 63 bounds covers $A$ with probability at least 95.3125%.

For any fixed true frequency and phase the argument uses only their true cell and direction. Consequently the curve defines a confidence set for one unknown line, and its maximum is also a valid band-wide upper limit. It does not bound an arbitrary superposition of lines. This inversion and the null scan are separate procedures.

## A fluctuating field with finite spectral width

A short record can sample a small amplitude even when the average density is high. This is the [stochastic-amplitude issue studied by Centers et al.](https://arxiv.org/abs/1905.13650). Use instead

$$
s(t)=A_0\operatorname{Re}\{Z(t)\exp(2\pi i f t)\}.
$$

Here $Z$ is a jointly proper, zero-mean stationary complex Gaussian process with $E|Z|^2=1$. Its spectral probability measure $\mu$ on offsets $\nu$ obeys $\int \nu^2 d\mu\le (10^{-6} f)^2$. This includes any displacement of the mean from the specified carrier. The RMS envelope is $A_0$, the real signal RMS is $A_0/\sqrt2$. We assume no particular spectral shape within the moment constraint.

Let $c(t)=E[Z(t)\overline{Z(0)}]=\int \exp(2\pi i\nu t)d\mu$. The decomposition $Z(t)=c(t)Z(0)+\eta(t)$ has the entire Gaussian residual independent of $Z(0)$. Set $R=|Z(0)|$ with $P(R<r)=1-\exp(-r^2)$ for $r\ge0$. At an observation time $\tau$ in bin $i$,

$$
|c(\tau)-1|^2\le E|Z(\tau)-Z(0)|^2\le d_i^2,\quad
d_i=2\pi\,10^{-6}(f_j+s/2)(|t_i|+B/86400).
$$

The second inequality follows by integrating the squared phasor difference. The mean component is a tone of amplitude $A_0R$ with row error bounded by $\epsilon'=\epsilon+\max_i d_i$. For the residual, $E|\eta(\tau)|^2\le d_i^2$ by least squares projection. Let $w$ be the bin averages of the real modulated residual before scaling by $A_0$. Properness halves the variance and Jensen's inequality gives $E\|w\|^2\le\sigma^2=\sum_i d_i^2/2$. This uses no independence between bins. $w$ remains independent of $R$.

Recompute $L_J$ with $\epsilon'$ and let $L=\min_J L_J$. Use the largest of the 63 bounds $W=\max_J\|g_J\|/(a_J L_J)$. Conditional on the field, with probability at least $63/64$ at least one row has the required score inequality for **measurement noise alone**. For this row

$$
A_0 R(x-\epsilon'\sqrt{n_J})\le \|g_J\|/x + A_0\|w\|.
$$

For $L>0$ this yields $W\ge A_0(R-\|w\|/L)$. Take $k=\sqrt{0.034}-\sigma/L$. For $k>0$,

$$
P(R<k+\|w\|/L)\le E[(k+\|w\|/L)^2]\le(k+\sigma/L)^2=0.034.
$$

The first step uses independence and the Rayleigh CDF. By a union bound, $W/k$ covers $A_0$ with probability at least $1-1/64-0.034=0.950375$ over field and noise together. If $L$ or $k$ is nonpositive return infinity. All cells gave finite limits. This guarantee is over realizations of the stated field family. Different halo distributions or fluctuating kernels would need their own argument.

## Physical interpretation

Following [Kobayashi et al., Eqs. (4) and (5)](https://arxiv.org/abs/2212.05721), in the leading nonrelativistic normalization use

$$
D=\sqrt F\,|-2.52d_e-d_{m_e}+0.046d_{m_q}+0.954d_g|,\qquad
A_* = D \sqrt{2G\rho_{\rm DM}/\pi}/(c f_{\rm Hz}).
$$

Here $d_{m_q}$ is the light-quark mass coefficient in that convention. Take $\rho_{\rm DM}=0.3$ GeV per cubic centimeter as **energy density** and $F$ as the scalar fraction. For the deterministic interpretation $A_*=A$ refers to a fixed local density. For the Gaussian interpretation $A_*=A_0$ is the envelope RMS at the assumed mean density. The latter uses the common carrier for the density conversion, neglecting kinetic corrections of order the fractional linewidth. The fractional amplitude bounds do not depend on this conversion. To bound $D$ use each cell's upper frequency edge. The mass label is $m c^2=h f_{\rm Hz}$.

[Arvanitaki, Huang and Van Tilburg](https://arxiv.org/abs/1405.2925) proposed sensitive clock tests. Other searches include [spatially separated oscillators](https://arxiv.org/abs/2312.13723) and [thorium spectroscopy](https://arxiv.org/abs/2602.16804). Our contribution is an independent analysis of a public Yb/Cs record with explicit timing and linewidth allowances. There is no claim of best sensitivity. The result leaves directions of exact cancellation unconstrained, requires the noise and response assumptions above, and falls far short of covering the full projected parameter space.
