# Trace Norm, Simultaneous Prediction, and the Log-Rank Problem

Peiwei Wu and Qian Peng · December 12, 2026  
Correspondence to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)  
[Manuscript](main.tex) · [Finite checks](verify.py) · [Repository](https://github.com/zxcipo753/log-rank-trace-norm-sub-one-third) · MIT

## Main results

Let $M$ be a finite Boolean matrix, $S=2M-\mathbf 1$ its sign encoding, and $r=\operatorname{rank}_{\mathbb R}M$. All ranks are over the reals.

**Theorem 1 (product measures).** For $\pi=p\otimes q$ put
$h_\pi(S)=\|\operatorname{diag}(\sqrt p)S\operatorname{diag}(\sqrt q)\|_*$, the sum of the weighted singular values. If $\operatorname{rank} S\le n$ and $n\ge2$, some monochromatic rectangle $R$ satisfies

$$
-\log\pi(R)\le C n^{1/6}h_\pi(S)^{1/3}\log^{13/3}(2n).
$$

**Theorem 2 (deterministic communication).** For $r\ge2$,

$$
D(M)\le C\min\left\{r^{1/3},\,r^{1/6}\gamma_2(S)^{1/3}\right\}\log^{13/3}(2r).
$$

Here $\gamma_2(S)$ is the infimum of $\max_x\|a_x\|\max_y\|b_y\|$ over real factorizations $S_{xy}=a_x^{\mathsf T}b_y$. The constants are independent of the input alphabet sizes.

Zhao Song and Xinzhi Zhang proved the $O(r^{1/3}\log^7(2r))$ bound in [*Communication is Bounded by Cubic Root of Rank*, hexagon:2612.01226v1](https://hexagonmath.org/pdf/2612.01226v1), Theorem 3.1. We use their mixed four-entry identity, Gaussian observation, tensor recursion, and interpolation framework from Sections 3.2–3.6. Two determinant penalties and one coupling across thresholds and kernel widths reduce the logarithmic exponent to $13/3$. The general rank exponent remains $1/3$.

- If $\gamma_2(S)=O(r^\beta)$, [Gaussian hyperplane rounding](https://arxiv.org/abs/1409.6366) gives $D(M)=O(r^\beta\log^2(2r))$ by the argument in Section 7. Theorem 2 gives a power $1/6+\beta/3$ strictly below both $\beta$ and $1/3$ exactly for $1/4<\beta<1/2$. In particular, $3/8$ gives $7/24$ and $5/14$ gives $2/7$. At $\beta=1/4$ rounding has the smaller logarithm, and at $\beta=1/2$ Theorem 2 improves the Song–Zhang logarithm. The same comparison holds if the uniform weighted trace norm is $O(u^\beta)$ on every submatrix of Boolean rank $u\ge2$.
- For minority mass $p_*=\min\{\pi(M=0),\pi(M=1)\}$, Theorem 1 gives

$$
-\log\pi(R)\le C(r+1)^{1/6}\left(1+\sqrt{(r+1)p_*}\right)^{1/3}\log^{13/3}(2r).
$$

[Cogentic, Lemma 3.2(1)](https://github.com/google-research/google-research/tree/master/cogentic_research_papers/logrank_conjecture) guarantees the majority color at cost $O(1+\sqrt{(r+1)p_*})$, which is stronger for $p_*\le r^{-1/2}$. Under the weaker assumption $p_*\le r^{-1/4}$, Theorem 1 improves the guaranteed power from $3/8$ to $7/24$ and allows either color. This conclusion concerns one product law. A protocol needs a bound that survives restriction.

## Protocol conversions

Section 8 gives direct proofs of the Gavinsky–Lovett bounds $D=O((R_{1/3}+1)\log^2(2r))$ and $D=O((\mathrm{IC}+1)\log^2(2r))$. Here $R_{1/3}$ is worst-case randomized communication at error $1/3$, and $\mathrm{IC}$ minimizes worst-distribution internal information at the same error.

For the minimum total weight $F$ of a fractional monochromatic cover of both colors and public-coin zero-error worst-input expected cost $R_0$, the paper proves

$$
D=O\left(\min\left\{(\log_2 F)^2,(\log_2 F)\log_2(2r)\right\}\right),
\qquad \log_2 F=O(R_0+1).
$$

The key step is $\log C=O(\log F)$ for the ordinary two-color cover number $C$, independently of alphabet sizes. The [classical cover simulations](https://www.cs.princeton.edu/techreports/1989/204.pdf) then give the deterministic bounds, including $D=O((R_0+1)^2)$.

## Reproducing the checks

Run from the repository root with Python 3.8 or newer. Only the standard library is required.

~~~sh
OMP_NUM_THREADS=1 python3 -W error -I -B verify.py
OMP_NUM_THREADS=1 python3 -O -W error -I -B verify.py
~~~

Both commands print byte-identical standard output ending in `PASS`. Its SHA-256 digest is

~~~text
3266fd4a658a815536c3d7ab4a9640992ab1773dc22465e149e034be55fc7ec3
~~~

The proofs for arbitrary dimensions are analytic. The script checks the maximum monochromatic area on all 512 Boolean three-by-three matrices. It checks the deletion phase and first-deletion messages on the 462 matrices of rank at least two, covering 516 deletions. It pairs 3 distinct rational square-root couplings with 15 nonempty masks each, for 45 coupling–test pairs.

Other checks cover 15 matrix families, 565 variational coordinate systems, specific covers and protocols, Fourier examples, scalar constants in the projection estimates, and exponent arithmetic. All 15 negative controls must be rejected, including the false bound on the number of distinct rows of a flat-spectrum example. Section 10 specifies the scope of each check.

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the framework and proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.
