# Cycle phases and diminishing returns of Gaussian measurements

Zirun Nie · Qiuzhen College, Tsinghua University · 10 December 2026 · Version 1.0

[Read the paper (PDF)](paper.pdf) · [Paper page](https://ghoulrabbit.github.io/hermitian-measurement-phases/) · [TeX source](paper.tex)

## When do noisy coordinate observations give diminishing reductions of Gaussian posterior variance?

For a fixed graph of edge phases, every choice of precision magnitudes has diminishing unweighted inverse-trace reductions under two exact coordinate observations if and only if the product of the negative precision phases on every simple cycle has nonnegative real part. This condition also gives mixed inequalities of every order for every target and every completely monotone spectral loss.

For a fixed precision the exact all-orders criterion allows cancellation among cycles on the same vertex set. It can be recovered from finitely many target-variance derivatives on one common loading ray.

For every n at least three, there are n-coordinate examples with condition number arbitrarily close to one in which all target comparisons through order n minus two are correct at every load. An exact comparison and a noisy derivative both fail at order n minus one.

## 高斯坐标观测在什么条件下有边际收益递减？

对于固定的复数边相位，所有权重下的两两观测都满足边际收益递减，当且仅当每条简单回路的相位乘积实部非负。单个矩阵允许同一顶点集上的回路相互抵消。两两观测正常时三阶比较会失效吗？会。更一般地，在任意维数 n≥3，前 n−2 阶可以在所有观测强度下都通过，到第 n−1 阶才第一次失败。反例的条件数还可以任意接近一。

## Earlier results and problem sources

Fornace's Problem 4.6 in the Simons workshop report concerns real diagonally dominant precisions. Colbrook and then Jain, Seth and Tomar treated the real problem and its signed Gaussian design extensions. The new question considers complex phases and the first order at which a comparison can fail. The finite coefficient lemma used in the proof is an earlier result of Bernardoff. It also answers Sra's Problem 6.2 about Hermitian closed-walk sums. [Simons workshop Problem 4.6](https://arxiv.org/abs/2602.05394) · [Colbrook](https://arxiv.org/abs/2607.19282) · [Jain, Seth and Tomar](https://arxiv.org/abs/2612.10331) · [Bernardoff](https://doi.org/10.3150/bj/1066418882) · [Sra](https://hexagonmath.org/2610.00730v1).

## Verification

The standard-library verifier uses Gaussian integers and rational principal minors. It checks seven two-observation reversals, 3,018 lower-order exact differences in dimensions three through eight, six strict highest-order reversals, a uniform perturbation certificate for noisy loads and an exact four-vertex cancellation. The general statements have mathematical proofs in the paper. Independent peer review and Lean formalization are pending. [Verification code](verify.py) · [Recorded output](verification.txt).

PDF SHA-256 `ed04a79e56854e228cc588411b7f0dd62868d830fd78ca68badb0cd0c53c18e8`.

## Citation

Zirun Nie. Cycle phases and diminishing returns of Gaussian measurements. Preprint, version 1.0, 10 December 2026. https://ghoulrabbit.github.io/hermitian-measurement-phases/
