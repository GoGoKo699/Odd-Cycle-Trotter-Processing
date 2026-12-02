# Three-round settings for local occupation

Consider an odd ring of $L\geq5$ sites, unit nearest-neighbor hopping, and no on-site terms. Assign a unit-modulus phase $z$ to the seam. Prepare a diagonal filling profile $p_a\in[0,1]$ and measure a single site occupation at time $T=rh$. For the line reference repeat the filling profile and the bond data with period $L$. A setting specifies the seam and a three-round word whose pulse fractions sum to one on each bond. Use that setting for all $r$ periods of a shot. The claims apply to every diagonal filling and to the local readout at a fixed site.

The [joint proof and exact coefficients](https://github.com/GoGoKo699/Twist-Averaged-Quantum-Dynamics/blob/4e98c51c66053aeabbdf79546f24f8b7decde28e/science/odd-ring-settings.md) give the minimum number of settings under two criteria. At fixed $T$ the averaged circuit has $O(h^2)$ weak step bias relative to the correspondingly weighted exact ring evolutions. The winding bias relative to a line with the same schedule and period-matched initialization vanishes for fewer than $2L$ hopping insertions.

| Seam control | Minimum frozen three-round settings | Attaining choice |
| --- | ---: | --- |
| Real phases available | 2 | Fixed $z=+1$ with a fair choice of forward or reverse |
| Seam restricted to $z=+i,-i$ | 4 | Independent fair choices of seam and order |

The reverse word has the opposite quadratic term in the logarithm, so the two orders remove the occupation bias linear in $h$ at each phase. With a real seam, interference between paths whose lifts differ by one odd-ring winding has an imaginary amplitude product. Occupation expectations therefore coincide at seam signs $+1$ and $-1$ even at a finite step size. The imaginary seams split the weak response into a neutral block and a first-winding block. The exact rank argument forces the two conditional coefficient vectors to agree and lie in the neutral kernel. Each vector then has zero cyclic sum. Every legal three-round word has odd cyclic sum, so each phase requires at least two orders. The [deterministic ring theorem](phased_rings.md) controls unitary error at one prescribed Hamiltonian and has its own four-round bound.

## Charge the experiment

Let $A$ contain the even bonds from $0$ to $L-3$, and let $B$ contain the odd bonds from $1$ to $L-2$. Write $S$ for the seam bond. The three-round words are $ABS$ and $SBA$. For the symmetric comparison, use $A_{1/2}S_{1/2}B S_{1/2}A_{1/2}$ and combine adjacent half-layers of $A$ between periods.

| Protocol | Frozen settings | Rounds per shot | Native calls per shot |
| --- | ---: | ---: | ---: |
| Real-seam forward/reverse | 2 | $3r$ | $Lr$ |
| Imaginary phase and order average | 4 | $3r$ | $Lr$ |
| Fixed $+i$ forward/reverse | 2 | $3r$ | $Lr$ |
| Deterministic palindrome at a real seam | 1 | $4r+1$ | $(L+1)r+(L-1)/2$ |
| Deterministic palindrome with both imaginary seams | 2 | $4r+1$ | $(L+1)r+(L-1)/2$ |

Forward/reverse at fixed $+i$ cancels the first-order step term. Its line bias still receives the single-winding contribution. With a fresh forward/reverse draw at each period the averaged experiment instead applies a power of the mean one-period channel. That controller uses two primitive orders per phase and realizes $2^r$ labeled order strings per phase. If the phase is fixed during each shot and drawn from both imaginary settings there are $2^{r+1}$ phase/order strings. Predrawing the order and merging identical boundary matchings gives $3r-(r-1)/2$ expected rounds in these examples.

With $N$ independent shots and a fresh setting chosen according to its weight on each shot, each recorded occupation is Bernoulli with the weighted expectation as its mean. The sample mean has variance at most $1/(4N)$. Proportional stratification across the settings also satisfies that bound. A statistical error budget $\epsilon_s$ at failure probability $\delta$ is met by $N\geq \log(2/\delta)/(2\epsilon_s^2)$. Charge $N$ total shots, multiply the per-shot rounds and calls by $N$, and record the distinct settings separately. For a fixed $L,T$, a second-order step bound $C(T,L)h^2$ uses $r$ of order $\epsilon_{\rm step}^{-1/2}$. The finite-size error is a separate term in the line accuracy budget.

## Compare against the same line

The comparison below uses $T=1$ and $r=32$. A table entry is the maximum absolute occupation error over the readout and all period-matched diagonal filling profiles. The estimator is compared directly to exact line evolution, whose occupation transition uses squared Bessel amplitudes summed over the images of each source residue.

| Protocol | $L=5$ | $L=7$ | $L=9$ |
| --- | ---: | ---: | ---: |
| Frozen real-seam forward/reverse | $4.4232\times10^{-4}$ | $3.1742\times10^{-4}$ | $3.1743\times10^{-4}$ |
| Frozen imaginary phase and order average | $2.5894\times10^{-4}$ | $3.1726\times10^{-4}$ | $3.1743\times10^{-4}$ |
| Frozen forward/reverse at fixed $+i$ | $1.3151\times10^{-1}$ | $1.5301\times10^{-2}$ | $1.2230\times10^{-3}$ |
| Fresh real-seam order each period | $2.7154\times10^{-4}$ | $1.7077\times10^{-4}$ | $1.7232\times10^{-4}$ |
| Deterministic real-seam palindrome | $2.2824\times10^{-4}$ | $1.3793\times10^{-4}$ | $1.4007\times10^{-4}$ |

At this step count a frozen three-round circuit uses 96 rounds and the palindrome uses 129. The palindrome's step bias is smaller in this example. At $L=7$ and $L=9$ its observed step-error coefficient is about $0.44$ of the frozen real-seam average. Comparing at a prescribed tolerance therefore requires choosing the step count for each formula. For $L=5$ the real exact-ring bias is $1.5781\times10^{-4}$ and the $+i$ exact-ring bias is $1.3152\times10^{-1}$, so increasing the number of steps alone leaves a different finite-size error in the two estimators.

At $T=1$ and nine sites, a step tolerance of $10^{-4}$ is met with 58 periods and 174 rounds for the frozen real pair, or 38 periods and 153 rounds for the real palindrome. The fresh real pair meets it with 42 periods, 126 scheduled rounds, and 105.5 expected rounds after boundary merging. These numbers use the same exact real-ring step target. Its residual line bias is about $3.12\times10^{-11}$.

Run [the comparison](../verification/compare_occupation_settings.py) for the step and line components at $r=16,32,64$, with optional total time, length and step-count arguments. It also includes a three-setting mixed-phase example whose neutral and first-winding derivatives cancel but whose full fixed-time weak bias is first order. The first surviving weak term can occur at ten hopping insertions on five sites.
