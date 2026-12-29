# Cubic scaling of near-optimal tours and regular factors in mean field and high dimensions

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 29 December 2026

[Paper](https://ghoulrabbit.github.io/aldous-percus-cubic-law-symmetric-tours/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/aldous-percus-cubic-law-symmetric-tours/) · [Version 1.0](https://github.com/GhoulRabbit/aldous-percus-cubic-law-symmetric-tours/tree/v1.0)

[certify.py](certify.py) · [check_extensions.py](check_extensions.py) · [check_local.py](check_local.py) · [check_patterns.py](check_patterns.py) · [degree.py](degree.py) · [degree.txt](degree.txt) · [expansion.py](expansion.py) · [expansion.txt](expansion.txt) · [extension_checks.txt](extension_checks.txt) · [local_checks.txt](local_checks.txt) · [pattern_checks.txt](pattern_checks.txt) · [verification.txt](verification.txt) · [verify.py](verify.py)

How much longer must a tour be if it replaces at least a fraction $\delta$ of the edges of a shortest tour? Does the excess have exponent three for **symmetric** random edge costs? Does the exponent depend on the pseudo-dimension?

[Aldous and Percus, PNAS (2003), pp. 11211–11213](https://doi.org/10.1073/pnas.1635191100) posed the question and predicted a cubic law for random-link tours and matchings. [Aldous and Bandyopadhyay, §7.6.1](https://doi.org/10.1214/105051605000000142) considered a matching constraint in expectation. [Aldous, Bordenave and Lelarge, p. 2383, item (i)](https://doi.org/10.1137/070709037) described the mean-field calculation among the examples motivating the study of scaling exponents.

**This paper proves the cubic law for undirected tours and perfect matchings at every positive pseudo-dimension.** It gives the full excess curve, its two endpoint asymptotics, and the joint behavior of optimal solutions at several quotas. The results apply to every fixed regular degree, including connected factors. For Euclidean points we obtain the curve in a joint high-dimensional limit.

## Independent edge costs

The graph is $K_n$ or $K_{n,n}$ with $N=n$ or $2n$ vertices. Take a fixed integer $b\ge1$, with $bN$ even. A feasible graph is a simple spanning $b$-regular factor, optionally required to be connected for $b\ge2$. The cases $b=1,2$ give perfect matchings and cycle covers. A connected 2-factor is a single Hamilton cycle.

Each undirected edge receives an independent nonnegative length with distribution $F(t)\sim a_0t^d$ at zero, $a_0,d>0$. Both orientations use the same length. Atoms are allowed. With $w_e=(a_0 n)^{1/d}L_e$, let $O$ be any optimum and put $D=b/2$. The minimum is over solutions of the same problem.

$$
\mathcal E_n(\delta)=\min_{|P\setminus O|\ge\delta N}
              \frac{w(P)-w(O)}N,\qquad 0\le\delta\le D.
$$

**Theorems 1.1–1.3.** The curve converges almost surely and uniformly, simultaneously for all reference optima. Its limit $\mathcal E_{b,d}$ is the same on both graph sequences and for both connectivity conventions. It is strictly convex and continuously differentiable in the interior. With graph size tending to infinity first,

$$
\mathcal E_{b,d}(\delta)\sim\kappa_{b,d}\delta^3,\qquad
\mathcal E_{b,d}'(\delta)\sim3\kappa_{b,d}\delta^2,\qquad
\kappa_{b,d}=\frac{\beta}{3\mathcal Z^2J^2}.
$$

Section 1.2 defines $\beta,\mathcal Z$ using the reference law on a Poisson weighted infinite tree, and $J$ by an ordinary differential equation. At degree at least two, candidates on both sides of the old cutoff contribute to the coefficient. Section 10 gives certified strict bounds.

| Pseudo-dimension one | Lower bound | Upper bound |
| --- | ---: | ---: |
| Symmetric tour, per vertex | 1.77724281180331264288 | 1.77724281180331264289 |
| Matching, per vertex | 2.13132494161927686053 | 2.13132494161927686054 |
| Matching, per matched edge | 0.53283123540481921513 | 0.53283123540481921514 |

The fraction of all edges replaced is $2\delta/b$. In matching, dividing both excess and number of changes by the number of matched edges gives $2\mathcal E_{1,d}(t/2)$ at changed fraction $t$, dividing the cubic coefficient by four. Using $n^{1/d}L_e$ multiplies the displayed cost constants by $a_0^{-1/d}$.

- With any finite positive moment of the length, the uniform convergence also holds in every finite $L^p$. An expected distance constraint gives the same uniform limit. Without moments this last conclusion still holds on compact subintervals of $[0,D)$. If every positive moment is infinite, complete disagreement has infinite expected cost excess at each sufficiently large finite size.
- Two solutions within $o(N)$ of the constrained minimum at a common, possibly varying quota differ on $o(N)$ edges. This holds almost surely and includes the endpoints.
- The limiting distance at price $\lambda$ is the inverse of $\mathcal E_{b,d}'$. The paper proves uniform convergence of all finite maximizing distances, and convergence of inverse prices on compact interior intervals, allowing finite jumps over the quota. The moving-quota derivative estimate requires the uniform profile error to be $o(\delta_n^3)$.

## Edge choices across quotas

**Theorem 1.5 and Propositions 8.1–8.2.** At any finite list of distinct interior quotas adjoin the reference and the complete-disagreement solution. Record a 1 when an edge is selected and 0 otherwise. Every nonzero word that avoids 1 at both endpoints simultaneously occurs at a positive limiting frequency in every open interval of scaled lengths. For example, the pattern **1010** means an original edge leaves, returns and finally leaves again. All triangle inequalities for the limiting symmetric-difference distance at three distinct quotas are strict.

The proof determines the joint support of the two message changes at any finite collection of positive prices, allowing infinite price. At zero price the ordered recursive law has $Y=Z=X$. Dropping the order adds exactly the solutions $Y=X-c,\ Z=X+c$, $c>0$. At every positive price the order follows from the recursion.

**Theorem 9.1.** Write $L=\log(1/u)$, $\mu_*=\mathbb E Y_\infty$ for the infinite-price message mean, and $S(u)=(\mathcal E_{b,d}(D)-\mathcal E_{b,d}(D-u))/u$. In pseudo-dimension one the saving per allowed shared edge is

$$
S(u)=L+(4b-3)\log L+1-2\mu_*-\log(2(4b-3)!)+o(1).
$$

For $d>1$ it is $2^{1-1/d}L^{1/d}-2\mu_*+o(1)$. For $0<d<1$ it is

$$
L^{1/d}+\frac{L^{1/d-1}}d
\left((2b-1-d)\log L+1+\log\frac{\Gamma(1+d)}{d^d(2b-2)!}+o(1)\right).
$$

The same theorem gives an asymptotic equivalent for the number of retained edges per vertex at a large price in each of the three regimes. For example, for a symmetric tour with $d=2$ at price $2t$ this number is

$$
u_{2t}\sim \frac{\sqrt{\pi/2}}{8}\,t^7
\exp\left(-2(t+\mu_*)^2-2\operatorname{Var}(Y_\infty)\right).
$$

For $d>1$ the proof controls the difference of the conditional message tails at finite and infinite prices to exponential accuracy before evaluating the convolution.

**Theorems 1.4 and 11.1.** After graph size and small quota, the coefficient has expansions to every fixed order as either $d$ or $b$ tends to infinity with the other fixed. In particular $d\kappa_{b,d}\to2/(3bJ^2)$ for fixed $b$. In the other direction,

$$
\frac32dJ^2 b^{1-1/d}\kappa_{b,d}
=1+\frac{(1-d)(d^2-2d+3)}{6d^4b^2}+O_d(b^{-3}).
$$

At $d=1$ the first correction is $-(e/4)^b/(\sqrt{\pi}b^{3/2})(1+O(1/b))$.

**Theorem 15.1.** In the independent model, belief propagation started at zero recovers reference neighbors with vanishing empirical error weighted by one plus edge length, almost surely. Size tends to infinity before iteration count. The proposals at any given step are directed lists and may require repair to form a feasible solution.

## A single Euclidean sample

**Theorem 12.1.** Take $N$ independent uniform points in a unit cube or flat unit torus of dimension $h$. For distance $\rho$ and Euclidean unit ball volume $v_h$, write $U=Nv_h\rho^h$, $r_h=p_h/h$ for a positive distance power $p_h$, and use cost $(U^{r_h}-1)/r_h$. Suppose $r_h\to r$ for any finite $r\ge0$ and $N,h\to\infty$ with

$$
h^{3/2}N^{-1/h}\to0\ \text{ in the cube},\qquad
h^{1/2}N^{-1/h}\to0\ \text{ on the torus}.
$$

The optimum per vertex and the entire replacement curve converge in every finite $L^p$, the latter uniformly. For $r>0$ the limiting excess is $\mathcal E_{b,1/r}/r$. For $r=0$ the limiting costs on the tree are logarithmic and the cubic coefficient is $2/(3bJ^2)$. For ordinary Euclidean distance, multiply the excess length per vertex by $h(Nv_h)^{1/h}$. Short augmentations and transport along a grid allow a bounded-degree forbidden graph chosen from the entire sample, including the whole optimal factor.

The fixed Euclidean dimension problem for $h\ge2$ remains open here. The geometric result concerns a single cloud. Its small-quota limit follows the joint geometric limit.

## Relation to prior results

- [Pagnani, Parisi and Ratiéville, equations (19)–(22)](https://doi.org/10.1103/PhysRevE.68.046706) give the positive-surcharge recursion for matching. [D’Ambrosio, Theorems A and B](https://hexagonmath.org/2612.04577v1) proves the cubic law and the exact constant for exponential matching and assignment in pseudo-dimension one. The limiting differential equation and comparison argument occur in that work.
- [Kenter, random assignment, Theorem 1.1](https://hexagonmath.org/2612.05077v1) treats $\sqrt n\ll k\ll n$ changed matches for exponential input. The [extended edition](https://doi.org/10.5281/zenodo.25464436), [§§17–19](https://github.com/jbk1998/math/tree/7546c2e50e09e26889263b3a500a6f68e629611b/papers/cubic-scaling/extended), treats both matching models with continuous $F(t)\sim at$, charged uniqueness and stability. For $F(t)=at+O(t^{1+\eta})$ with $\eta>0$, Theorem 19.1 gives a logarithmic window in both models. Corollary 19.2 in square assignment allows changed fractions in $[x_n,c_n]$ when $0<x_n\le c_n\to0$ and $n^{-\theta}(\log n)^{2+2\theta}=o(x_n^2)$ with $\theta=\min(\eta,1)$.
- [Kenter’s asymmetric tour theorem](https://hexagonmath.org/2612.06148v1) uses independent directed exponential costs and proves a simultaneous window above $\sqrt{\log n/n}$ in changed fraction. Here the tour uses shared undirected costs and the graph limit is first.
- [Vine, Theorems 1–3, Corollary 4 and §§7–8](https://doi.org/10.5281/zenodo.25580049) gives unconstrained tour and 2-factor limits, the uncharged recursive law and endogeny in all degrees and positive pseudo-dimensions, and stability for partial factors. The two-Poisson comparison is already in that paper. Its §1.4 also reports related independent work by Vázquez Velasco. [Light](https://hexagonmath.org/2612.10128v1) studies the unperturbed costs and local optimizers. The present charged problem requires stability at positive prescribed distances and completion even when all reference edges are forbidden.
- [D’Achille, Goldman, Grotto, Mattesini and Trevisan, Theorem 1.1 and §11, p. 62](https://hexagonmath.org/pdf/2612.01782v1#page=62) study unconstrained one-sample costs. Their exact-degree and tour comparison has $0<r<1$. Here we also obtain $r\ge1$ and connected higher degrees, together with the constrained curve. Their [two-sample assignment result, version 2](https://hexagonmath.org/2611.00982v2) already includes all fixed positive ratios on Euclidean tori.
- [Salez and Shah](https://arxiv.org/abs/0902.0585) prove the random assignment iteration result. See also [Khandwawala](https://arxiv.org/abs/1405.1316), [Kleptsyn and Triestino](https://arxiv.org/abs/1610.06946) and [Murthy’s project description](https://cni.iisc.ac.in/highlights/janakymurthy2025/) for the uncharged tree problem.

## 平均场和高维模型中近优巡回与正则因子的三次律

**原题**　给完全图每条无向边独立抽取长度，找到最短哈密顿回路后，强制另一条回路至少换掉原来的一定比例的边，最少要多走多远？换成完美匹配后，小比例换边的代价是否也服从三次律？指数会随伪维数改变吗？

[Aldous 与 Percus 在 2003 年 PNAS 论文](https://doi.org/10.1073/pnas.1635191100)中提出平均场预测。已有工作解决了伪维数一的匹配和指派，以及边的两个方向费用独立的有向巡回。无约束无向巡回的最优费用与稳定性也已有全正伪维数结果。

本稿对所有 $d>0$ 证明无向对称旅行商、完美匹配和任意固定正整数度 $b$ 的正配额三次律。完全图和完全平衡二分图得到同一条极限曲线，$b\ge2$ 时可要求连通。先令图规模趋于无穷，再令每顶点要求替换的边数 $\delta$ 趋于零。边长分布满足 $F(t)\sim a_0t^d$，按 $(a_0n)^{1/d}$ 缩放。无向巡回在 $d=1$ 的三次系数约为 1.7772428118。匹配中，换边比例为 $2\delta$，按每匹配边计算的三次系数约为 0.5328312354。

定理 1.5 给出不同配额最优解之间的联合规律。一条边在原解中入选，在第一档配额落选，在更高配额重新入选，最后在完全换边时落选。这种次序在极限中占正比例。定理 9.1 给出高罚价下留边密度的精确等价式和接近完全换边时的费用修正。定理 11.1 给出固定伪维数下度数趋于无穷的展开，首个逆幂项相消。

定理 12.1 处理单样本高维欧氏问题。点数和维数按上面的条件同时增大，距离幂次与维数之比可趋于任意有限非负值。该结论包含整条换边曲线、幂比至少一的范围及高阶连通因子。每个固定欧氏维数下的三次预测另需证明。

## Reproduction

Use XeLaTeX with Times New Roman and TeX Gyre Termes Math. From this directory run the following commands. The checks use only the Python 3.10+ standard library with assertions enabled.

~~~text
xelatex -no-shell-escape -halt-on-error -interaction=nonstopmode paper.tex
xelatex -no-shell-escape -halt-on-error -interaction=nonstopmode paper.tex
xelatex -no-shell-escape -halt-on-error -interaction=nonstopmode paper.tex
python verify.py
~~~

| Program | Saved output | Scope |
| --- | --- | --- |
| [certify.py](certify.py) | [verification.txt](verification.txt) | Integer interval enclosures, two shooting trials and the regularized tour integral |
| [check_local.py](check_local.py) | [local_checks.txt](local_checks.txt) | Rank tests, ties, rotations and path joins |
| [check_extensions.py](check_extensions.py) | [extension_checks.txt](extension_checks.txt) | Poisson derivative polynomials, threshold and inverse-price tests, matching deficits, projections |
| [check_patterns.py](check_patterns.py) | [pattern_checks.txt](pattern_checks.txt) | Joint score lists, admissible decision words, boundary cases and beta integrals |
| [expansion.py](expansion.py) | [expansion.txt](expansion.txt) | Formal high-dimensional recursion through order three |
| [degree.py](degree.py) | [degree.txt](degree.txt) | Formal large-degree recursion through order three |

[verify.py](verify.py) runs the six programs sequentially and compares their outputs with the saved transcripts, normalizing line endings. The paper supplies the analytic error estimates and the limit proofs. These checks cover finite calculations. The main theorems have no accompanying Lean formalization.

## Citation

Zirun Nie. Cubic scaling of near-optimal tours and regular factors in mean field and high dimensions. Preprint, version 1.0, 29 December 2026. https://github.com/GhoulRabbit/aldous-percus-cubic-law-symmetric-tours/tree/v1.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

~~~bibtex
@unpublished{Nie2026CubicRandomLink,
  author = {Nie, Zirun},
  title = {Cubic scaling of near-optimal tours and regular factors in mean field and high dimensions},
  year = {2026},
  note = {Version 1.0, 29 December 2026},
  url = {https://github.com/GhoulRabbit/aldous-percus-cubic-law-symmetric-tours/tree/v1.0}
}
~~~
